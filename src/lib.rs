//! `PhyloSeqGlom` PluMA plugin — taxonomy agglomeration (`tax_glom`).
//!
//! Replaces phyloseq's `tax_glom(physeq, level)`: groups OTU rows that share
//! the same value at a chosen taxonomy rank and sums their per-sample
//! abundances, producing a smaller `phyloseq`-shaped triple of CSVs.
//!
//! ## I/O contract
//!
//! Matches `microbiome::read_csv2phyloseq` + `microbiome::write_phyloseq`:
//!
//! - **OTU file** (`OTU`): comma- or tab-delimited, taxa as rows, samples as
//!   columns. First column = OTU IDs. Header row = sample IDs.
//! - **Taxonomy file** (`TAX`): taxa as rows, taxonomy ranks as columns
//!   (Kingdom, Phylum, Class, Order, Family, Genus, Species or any subset).
//!   First column = OTU IDs (same set as the OTU file).
//! - **Metadata file** (`META`): samples as rows, arbitrary metadata
//!   columns. First column = sample IDs. Pass-through only — `tax_glom`
//!   doesn't touch metadata, the plugin just copies it to the output dir.
//! - **Level** (`LEVEL`): the taxonomy column to glom by (case-insensitive
//!   match against the TAX file's headers, or zero-based index).
//!
//! ## Output
//!
//! `output()` receives a destination directory path; the plugin writes three
//! CSVs into it (same names `write_phyloseq` emits with `type="OTU"/
//! "TAXONOMY"/"METADATA"`):
//!
//! - `<dir>/otu_table.csv` — agglomerated OTU table (one row per glom group).
//! - `<dir>/tax_table.csv` — taxonomy truncated to ranks up to and including
//!   the glom level; OTU IDs are the level-value identifiers themselves.
//! - `<dir>/metadata_table.csv` — copy of the input metadata.

use indexmap::IndexMap;
use pluma_plugin_trait::PluMAPlugin;
use std::collections::HashMap;
use std::error::Error;
use std::ffi::CStr;
use std::fs;
use std::os::raw::c_char;
use std::path::{Path, PathBuf};

// ---------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------

/// Resolve a path referenced *inside* a parameter file against the PluMA
/// pipeline convention (`<prefix>/parameters/<name>.txt` → resolve against
/// `<prefix>`). Falls back to the parameter file's parent directory, then
/// the raw value.
pub fn resolve_input_path(param_file: &Path, value: &str) -> PathBuf {
    let p = Path::new(value);
    if p.is_absolute() {
        return p.to_path_buf();
    }
    let param_dir = param_file.parent();
    let prefix = param_dir.and_then(Path::parent);
    if let Some(pre) = prefix {
        let candidate = pre.join(p);
        if candidate.exists() {
            return candidate;
        }
    }
    if let Some(pd) = param_dir {
        let candidate = pd.join(p);
        if candidate.exists() {
            return candidate;
        }
    }
    prefix
        .map(|pre| pre.join(p))
        .unwrap_or_else(|| p.to_path_buf())
}

fn read_parameters<P: AsRef<Path>>(path: P) -> Result<HashMap<String, String>, Box<dyn Error>> {
    let text = fs::read_to_string(path)?;
    let mut params = HashMap::new();
    for raw in text.lines() {
        let line = raw.split('#').next().map(|s| s.trim()).unwrap_or("");
        if line.is_empty() {
            continue;
        }
        let mut it = line.split_whitespace();
        if let (Some(k), Some(v)) = (it.next(), it.next()) {
            params.insert(k.to_string(), v.to_string());
        }
    }
    Ok(params)
}

// ---------------------------------------------------------------------------
// CSV readers — same shape phyloseq's read_csv2phyloseq accepts.
// ---------------------------------------------------------------------------

pub struct OtuTable {
    pub samples: Vec<String>,
    pub otus: Vec<String>,
    /// `counts[otu_index][sample_index]`
    pub counts: Vec<Vec<f64>>,
}

pub struct TaxTable {
    pub ranks: Vec<String>,
    pub otus: Vec<String>,
    /// `taxonomy[otu_index][rank_index]`
    pub taxonomy: Vec<Vec<String>>,
}

pub struct MetaTable {
    pub columns: Vec<String>,
    pub samples: Vec<String>,
    /// `rows[sample_index][col_index]`
    pub rows: Vec<Vec<String>>,
}

fn auto_reader<P: AsRef<Path>>(path: P) -> Result<csv::Reader<std::fs::File>, Box<dyn Error>> {
    // Detect delimiter from the first line: tab if any tab is present, else comma.
    let head = fs::read_to_string(&path)?
        .lines()
        .next()
        .unwrap_or("")
        .to_string();
    let delim = if head.contains('\t') { b'\t' } else { b',' };
    Ok(csv::ReaderBuilder::new()
        .has_headers(true)
        .flexible(true)
        .delimiter(delim)
        .from_path(path)?)
}

pub fn read_otu_table<P: AsRef<Path>>(path: P) -> Result<OtuTable, Box<dyn Error>> {
    let mut reader = auto_reader(path)?;
    let headers = reader.headers()?.clone();
    let samples: Vec<String> = headers.iter().skip(1).map(|s| s.to_string()).collect();
    let mut otus = Vec::new();
    let mut counts: Vec<Vec<f64>> = Vec::new();
    for record in reader.records() {
        let record = record?;
        let mut it = record.iter();
        if let Some(otu) = it.next() {
            otus.push(otu.to_string());
            let row: Vec<f64> = it.map(|s| s.trim().parse::<f64>().unwrap_or(0.0)).collect();
            counts.push(row);
        }
    }
    Ok(OtuTable { samples, otus, counts })
}

pub fn read_tax_table<P: AsRef<Path>>(path: P) -> Result<TaxTable, Box<dyn Error>> {
    let mut reader = auto_reader(path)?;
    let headers = reader.headers()?.clone();
    let ranks: Vec<String> = headers.iter().skip(1).map(|s| s.to_string()).collect();
    let mut otus = Vec::new();
    let mut taxonomy: Vec<Vec<String>> = Vec::new();
    for record in reader.records() {
        let record = record?;
        let mut it = record.iter();
        if let Some(otu) = it.next() {
            otus.push(otu.to_string());
            taxonomy.push(it.map(|s| s.to_string()).collect());
        }
    }
    Ok(TaxTable { ranks, otus, taxonomy })
}

pub fn read_meta_table<P: AsRef<Path>>(path: P) -> Result<MetaTable, Box<dyn Error>> {
    let mut reader = auto_reader(path)?;
    let headers = reader.headers()?.clone();
    let columns: Vec<String> = headers.iter().skip(1).map(|s| s.to_string()).collect();
    let mut samples = Vec::new();
    let mut rows: Vec<Vec<String>> = Vec::new();
    for record in reader.records() {
        let record = record?;
        let mut it = record.iter();
        if let Some(s) = it.next() {
            samples.push(s.to_string());
            rows.push(it.map(|s| s.to_string()).collect());
        }
    }
    Ok(MetaTable { columns, samples, rows })
}

// ---------------------------------------------------------------------------
// tax_glom
// ---------------------------------------------------------------------------

pub struct GlomResult {
    pub samples: Vec<String>,
    /// One row per glom group. `groups[i]` is the value of the chosen rank.
    pub groups: Vec<String>,
    /// `counts[group][sample]` — summed abundance.
    pub counts: Vec<Vec<f64>>,
    /// Taxonomy of each group: ranks up to and including the glom level.
    pub tax_ranks: Vec<String>,
    /// `tax_table[group][rank]` — the consensus taxonomy. If the OTUs in a
    /// group disagree at a rank shallower than the glom level, the entry is
    /// left empty (matches phyloseq's behaviour, which only keeps consistent
    /// upstream ranks).
    pub tax_table: Vec<Vec<String>>,
}

/// Run `tax_glom` on aligned OTU + taxonomy tables.
///
/// `level` is matched case-insensitively against the taxonomy column headers
/// (e.g. `"Genus"`), or parsed as a zero-based index if it's all digits.
/// Returns an error if `level` is unknown.
pub fn tax_glom(
    otu: &OtuTable,
    tax: &TaxTable,
    level: &str,
) -> Result<GlomResult, Box<dyn Error>> {
    let level_idx = resolve_rank_index(&tax.ranks, level)?;
    let tax_by_otu: HashMap<&str, &Vec<String>> = tax
        .otus
        .iter()
        .map(|s| s.as_str())
        .zip(tax.taxonomy.iter())
        .collect();

    let mut groups: IndexMap<String, Vec<usize>> = IndexMap::new();
    let mut group_sources: Vec<Option<&Vec<String>>> = Vec::new();

    for (otu_idx, otu_id) in otu.otus.iter().enumerate() {
        let row = match tax_by_otu.get(otu_id.as_str()) {
            Some(r) => *r,
            None => continue, // OTU has no taxonomy → drop, matching phyloseq
        };
        let value = row
            .get(level_idx)
            .map(|s| s.trim().to_string())
            .unwrap_or_default();
        if value.is_empty() {
            continue; // Unassigned at glom level → drop, matching phyloseq
        }
        let entry = groups.entry(value).or_default();
        entry.push(otu_idx);
        if group_sources.len() < groups.len() {
            group_sources.push(Some(row));
        }
    }

    let n_samples = otu.samples.len();
    let mut counts: Vec<Vec<f64>> = Vec::with_capacity(groups.len());
    let mut tax_table: Vec<Vec<String>> = Vec::with_capacity(groups.len());
    let group_keys: Vec<String> = groups.keys().cloned().collect();

    for (gi, (_value, otu_indices)) in groups.iter().enumerate() {
        let mut row = vec![0.0; n_samples];
        for &oi in otu_indices {
            for (si, &v) in otu.counts[oi].iter().enumerate().take(n_samples) {
                row[si] += v;
            }
        }
        counts.push(row);

        // Build consensus taxonomy across `otu_indices` up to and including
        // the glom level. If OTUs in the group disagree at a shallower rank,
        // mark that rank empty.
        let n_ranks = level_idx + 1;
        let mut consensus = vec![String::new(); n_ranks];
        if let Some(&first_idx) = otu_indices.first() {
            for r in 0..n_ranks {
                let first = tax.taxonomy[first_idx]
                    .get(r)
                    .cloned()
                    .unwrap_or_default();
                let mut uniform = true;
                for &oi in otu_indices.iter().skip(1) {
                    let v = tax.taxonomy[oi].get(r).cloned().unwrap_or_default();
                    if v != first {
                        uniform = false;
                        break;
                    }
                }
                if uniform {
                    consensus[r] = first;
                }
            }
        }
        // Force the glom level to the group key, defensively.
        consensus[level_idx] = group_keys[gi].clone();
        tax_table.push(consensus);
    }

    Ok(GlomResult {
        samples: otu.samples.clone(),
        groups: group_keys,
        counts,
        tax_ranks: tax.ranks.iter().take(level_idx + 1).cloned().collect(),
        tax_table,
    })
}

fn resolve_rank_index(ranks: &[String], level: &str) -> Result<usize, Box<dyn Error>> {
    if let Ok(idx) = level.parse::<usize>() {
        if idx < ranks.len() {
            return Ok(idx);
        }
        return Err(format!(
            "rank index {idx} out of range (have {} ranks)",
            ranks.len()
        )
        .into());
    }
    let lower = level.to_ascii_lowercase();
    for (i, r) in ranks.iter().enumerate() {
        if r.to_ascii_lowercase() == lower {
            return Ok(i);
        }
    }
    Err(format!(
        "rank '{level}' not found in taxonomy columns {:?}",
        ranks
    )
    .into())
}

// ---------------------------------------------------------------------------
// Plugin
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Default)]
pub struct PhyloSeqGlomPlugin {
    otu_path: Option<PathBuf>,
    tax_path: Option<PathBuf>,
    meta_path: Option<PathBuf>,
    level: Option<String>,
    glom: Option<GlomCache>,
    meta: Option<MetaCache>,
}

#[derive(Debug, Clone)]
struct GlomCache {
    samples: Vec<String>,
    groups: Vec<String>,
    counts: Vec<Vec<f64>>,
    tax_ranks: Vec<String>,
    tax_table: Vec<Vec<String>>,
}

#[derive(Debug, Clone)]
struct MetaCache {
    columns: Vec<String>,
    samples: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl PhyloSeqGlomPlugin {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn groups(&self) -> &[String] {
        self.glom
            .as_ref()
            .map(|g| g.groups.as_slice())
            .unwrap_or(&[])
    }

    pub fn num_groups(&self) -> usize {
        self.glom.as_ref().map(|g| g.groups.len()).unwrap_or(0)
    }
}

impl PluMAPlugin for PhyloSeqGlomPlugin {
    fn input(&mut self, filepath: String) -> Result<(), Box<dyn Error>> {
        let param_file = PathBuf::from(&filepath);
        let params = read_parameters(&param_file)?;
        let otu = params.get("OTU").ok_or("parameter file missing 'OTU'")?;
        let tax = params.get("TAX").ok_or("parameter file missing 'TAX'")?;
        let meta = params.get("META").ok_or("parameter file missing 'META'")?;
        self.otu_path = Some(resolve_input_path(&param_file, otu));
        self.tax_path = Some(resolve_input_path(&param_file, tax));
        self.meta_path = Some(resolve_input_path(&param_file, meta));
        self.level = Some(
            params
                .get("LEVEL")
                .ok_or("parameter file missing 'LEVEL'")?
                .clone(),
        );
        Ok(())
    }

    fn run(&mut self) -> Result<(), Box<dyn Error>> {
        let otu = read_otu_table(self.otu_path.as_ref().ok_or("input() not called")?)?;
        let tax = read_tax_table(self.tax_path.as_ref().ok_or("input() not called")?)?;
        let meta = read_meta_table(self.meta_path.as_ref().ok_or("input() not called")?)?;
        let level = self.level.as_ref().ok_or("input() not called")?;
        let result = tax_glom(&otu, &tax, level)?;
        self.glom = Some(GlomCache {
            samples: result.samples,
            groups: result.groups,
            counts: result.counts,
            tax_ranks: result.tax_ranks,
            tax_table: result.tax_table,
        });
        self.meta = Some(MetaCache {
            columns: meta.columns,
            samples: meta.samples,
            rows: meta.rows,
        });
        Ok(())
    }

    fn output(&mut self, filepath: String) -> Result<(), Box<dyn Error>> {
        // PluMA's `write_phyloseq(y, path=outputfile)` treats outputfile as a
        // directory. Mirror that: create it if needed, then emit the three
        // CSVs by their phyloseq-conventional names.
        let dir = PathBuf::from(&filepath);
        fs::create_dir_all(&dir)?;

        let glom = self.glom.as_ref().ok_or("run() not called")?;
        let meta = self.meta.as_ref().ok_or("run() not called")?;

        // otu_table.csv — first column blank (OTU id), then samples
        {
            let mut w = csv::Writer::from_path(dir.join("otu_table.csv"))?;
            let mut header = vec!["".to_string()];
            header.extend(glom.samples.iter().cloned());
            w.write_record(&header)?;
            for (gi, g) in glom.groups.iter().enumerate() {
                let mut row = vec![g.clone()];
                for &v in &glom.counts[gi] {
                    row.push(format!("{v:.6}"));
                }
                w.write_record(&row)?;
            }
            w.flush()?;
        }

        // tax_table.csv — first column blank (OTU id = glom group), then ranks
        {
            let mut w = csv::Writer::from_path(dir.join("tax_table.csv"))?;
            let mut header = vec!["".to_string()];
            header.extend(glom.tax_ranks.iter().cloned());
            w.write_record(&header)?;
            for (gi, g) in glom.groups.iter().enumerate() {
                let mut row = vec![g.clone()];
                for rank_val in &glom.tax_table[gi] {
                    row.push(rank_val.clone());
                }
                w.write_record(&row)?;
            }
            w.flush()?;
        }

        // metadata_table.csv — copy through
        {
            let mut w = csv::Writer::from_path(dir.join("metadata_table.csv"))?;
            let mut header = vec!["".to_string()];
            header.extend(meta.columns.iter().cloned());
            w.write_record(&header)?;
            for (si, sample) in meta.samples.iter().enumerate() {
                let mut row = vec![sample.clone()];
                row.extend(meta.rows[si].iter().cloned());
                w.write_record(&row)?;
            }
            w.flush()?;
        }

        Ok(())
    }
}

// ---------------------------------------------------------------------------
// FFI exports
// ---------------------------------------------------------------------------

#[unsafe(no_mangle)]
pub extern "C" fn PhyloSeqGlom_plugin_create() -> *mut std::ffi::c_void {
    Box::into_raw(Box::new(PhyloSeqGlomPlugin::new())) as *mut std::ffi::c_void
}

#[unsafe(no_mangle)]
pub extern "C" fn PhyloSeqGlom_plugin_destroy(ptr: *mut std::ffi::c_void) {
    if !ptr.is_null() {
        unsafe {
            let _ = Box::from_raw(ptr as *mut PhyloSeqGlomPlugin);
        }
    }
}

#[unsafe(no_mangle)]
pub extern "C" fn PhyloSeqGlom_plugin_input(ptr: *mut std::ffi::c_void, filename: *const c_char) {
    if ptr.is_null() || filename.is_null() {
        return;
    }
    unsafe {
        let plugin = &mut *(ptr as *mut PhyloSeqGlomPlugin);
        let s = CStr::from_ptr(filename).to_str().unwrap_or("").to_string();
        if let Err(e) = plugin.input(s) {
            eprintln!("[PhyloSeqGlom] input error: {e}");
        }
    }
}

#[unsafe(no_mangle)]
pub extern "C" fn PhyloSeqGlom_plugin_run(ptr: *mut std::ffi::c_void) {
    if ptr.is_null() {
        return;
    }
    unsafe {
        let plugin = &mut *(ptr as *mut PhyloSeqGlomPlugin);
        if let Err(e) = plugin.run() {
            eprintln!("[PhyloSeqGlom] run error: {e}");
        }
    }
}

#[unsafe(no_mangle)]
pub extern "C" fn PhyloSeqGlom_plugin_output(ptr: *mut std::ffi::c_void, filename: *const c_char) {
    if ptr.is_null() || filename.is_null() {
        return;
    }
    unsafe {
        let plugin = &mut *(ptr as *mut PhyloSeqGlomPlugin);
        let s = CStr::from_ptr(filename).to_str().unwrap_or("").to_string();
        if let Err(e) = plugin.output(s) {
            eprintln!("[PhyloSeqGlom] output error: {e}");
        }
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::{tempdir, NamedTempFile};

    fn tmp(content: &str) -> NamedTempFile {
        let mut f = NamedTempFile::new().unwrap();
        write!(f, "{content}").unwrap();
        f
    }

    fn fixture_inputs() -> (NamedTempFile, NamedTempFile, NamedTempFile) {
        let otu = tmp(concat!(
            "OTU,S1,S2,S3\n",
            "asv1,10,0,5\n",
            "asv2,5,5,5\n",
            "asv3,0,20,10\n",
            "asv4,3,3,3\n",
        ));
        let tax = tmp(concat!(
            "OTU,Kingdom,Phylum,Genus\n",
            "asv1,Bacteria,Firmicutes,Lactobacillus\n",
            "asv2,Bacteria,Firmicutes,Lactobacillus\n",
            "asv3,Bacteria,Bacteroidetes,Bacteroides\n",
            "asv4,Bacteria,Bacteroidetes,Prevotella\n",
        ));
        let meta = tmp("sample,Description\nS1,Case\nS2,Control\nS3,Case\n");
        (otu, tax, meta)
    }

    #[test]
    fn glom_sums_lactobacillus_and_keeps_others() {
        let otu = read_otu_table(fixture_inputs().0.path()).unwrap();
        let tax = read_tax_table(fixture_inputs().1.path()).unwrap();
        let r = tax_glom(&otu, &tax, "Genus").unwrap();
        // Three Genera: Lactobacillus (asv1+asv2), Bacteroides (asv3), Prevotella (asv4)
        assert_eq!(r.groups.len(), 3);
        let by_genus: HashMap<&String, &Vec<f64>> =
            r.groups.iter().zip(r.counts.iter()).collect();
        assert_eq!(by_genus.get(&"Lactobacillus".to_string()).unwrap(), &&vec![15.0, 5.0, 10.0]);
        assert_eq!(by_genus.get(&"Bacteroides".to_string()).unwrap(), &&vec![0.0, 20.0, 10.0]);
        assert_eq!(by_genus.get(&"Prevotella".to_string()).unwrap(), &&vec![3.0, 3.0, 3.0]);
    }

    #[test]
    fn glom_at_phylum_level_collapses_to_two_groups() {
        let (otu_f, tax_f, _) = fixture_inputs();
        let otu = read_otu_table(otu_f.path()).unwrap();
        let tax = read_tax_table(tax_f.path()).unwrap();
        let r = tax_glom(&otu, &tax, "Phylum").unwrap();
        assert_eq!(r.groups.len(), 2);
        assert_eq!(r.tax_ranks, vec!["Kingdom".to_string(), "Phylum".to_string()]);
    }

    #[test]
    fn plugin_lifecycle_writes_three_csvs() {
        let (otu_f, tax_f, meta_f) = fixture_inputs();
        let params = format!(
            "OTU {}\nTAX {}\nMETA {}\nLEVEL Genus\n",
            otu_f.path().display(),
            tax_f.path().display(),
            meta_f.path().display()
        );
        let pf = tmp(&params);

        let mut plugin = PhyloSeqGlomPlugin::new();
        plugin
            .input(pf.path().to_string_lossy().into_owned())
            .unwrap();
        plugin.run().unwrap();
        assert_eq!(plugin.num_groups(), 3);

        let outdir = tempdir().unwrap();
        plugin
            .output(outdir.path().to_string_lossy().into_owned())
            .unwrap();

        for f in ["otu_table.csv", "tax_table.csv", "metadata_table.csv"] {
            let p = outdir.path().join(f);
            assert!(p.exists(), "{f} should exist");
            let content = std::fs::read_to_string(&p).unwrap();
            assert!(!content.is_empty(), "{f} should be non-empty");
        }
    }

    #[test]
    fn resolve_input_path_uses_pluma_prefix_convention() {
        let tmp = tempfile::tempdir().unwrap();
        let prefix = tmp.path();
        let params_dir = prefix.join("parameters");
        std::fs::create_dir_all(&params_dir).unwrap();
        let target = prefix.join("glom_otu.csv");
        std::fs::write(&target, "OTU\n").unwrap();
        let param_file = params_dir.join("foo.txt");
        std::fs::write(&param_file, "").unwrap();
        assert_eq!(resolve_input_path(&param_file, "glom_otu.csv"), target);
    }

    #[test]
    fn resolve_input_path_preserves_absolute() {
        assert_eq!(
            resolve_input_path(Path::new("/etc/foo.txt"), "/abs/x.csv"),
            PathBuf::from("/abs/x.csv")
        );
    }

    #[test]
    fn ffi_lifecycle_round_trip() {
        let ptr = PhyloSeqGlom_plugin_create();
        assert!(!ptr.is_null());
        PhyloSeqGlom_plugin_destroy(ptr);
    }

    #[test]
    fn unknown_rank_returns_error() {
        let (otu_f, tax_f, _) = fixture_inputs();
        let otu = read_otu_table(otu_f.path()).unwrap();
        let tax = read_tax_table(tax_f.path()).unwrap();
        assert!(tax_glom(&otu, &tax, "Species").is_err());
    }
}

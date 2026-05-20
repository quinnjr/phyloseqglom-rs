# phyloseqglom-rs

Rust replacement for the **PhyloSeqGlom** PluMA plugin — taxonomy
agglomeration (`tax_glom`).

Groups OTU rows that share the same value at a chosen taxonomy rank and sums
their per-sample abundances, producing a smaller phyloseq-shaped triple of
CSVs that drops straight into downstream plugins.

## Plugin contract

Implements [`pluma-plugin-trait`](https://crates.io/crates/pluma-plugin-trait)
and exports `PhyloSeqGlom_plugin_{create,destroy,input,run,output}`. PluMA's
Rust loader resolves these via `dlsym` after `dlopen`ing
`libPhyloSeqGlomPlugin.so`.

## Parameter file

Whitespace-delimited (`#` comments ignored). Same keys as the R plugin:

```
OTU      otu_table.csv
TAX      tax_table.csv
META     metadata_table.csv
LEVEL    Genus
```

- **OTU** — taxa as rows, samples as columns, first column = OTU IDs.
  Comma- or tab-delimited (auto-detected).
- **TAX** — taxa as rows, taxonomy ranks as columns, first column = OTU IDs
  (must align with the OTU file).
- **META** — samples as rows, arbitrary metadata columns, first column =
  sample IDs. Passed through unchanged.
- **LEVEL** — taxonomy column to glom by (case-insensitive name like
  `"Genus"`, or zero-based index).

## Output

PluMA passes `output()` a *destination directory*; the plugin writes three
CSVs into it (the names `microbiome::write_phyloseq` emits):

- `<dir>/otu_table.csv` — agglomerated OTU table (one row per glom group).
- `<dir>/tax_table.csv` — taxonomy truncated to ranks up to and including the
  glom level.
- `<dir>/metadata_table.csv` — pass-through copy of the input metadata.

OTUs with no taxonomy entry or an empty value at the glom level are dropped,
matching phyloseq's behaviour.

## Building

```bash
cargo build --release
```

Output: `target/release/libphyloseqglom.so`.

## Installing into a PluMA tree

```bash
cd /path/to/PluMA/plugins
mkdir -p PhyloSeqGlom
ln -sfn ../../../phyloseqglom-rs/target/release/libphyloseqglom.so \
        PhyloSeqGlom/libPhyloSeqGlomPlugin.so
ln -sfn ../../../phyloseqglom-rs/Cargo.toml PhyloSeqGlom/Cargo.toml
```

## Tests and benchmarks

```bash
cargo test
cargo bench   # 500/2000/10000 OTU tables glommed at Genus
```

## License

MIT

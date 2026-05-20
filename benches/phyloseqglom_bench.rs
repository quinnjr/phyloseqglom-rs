use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use phyloseqglom::{tax_glom, OtuTable, TaxTable};
use std::hint::black_box;

fn fixtures(n_otus: usize, n_samples: usize, n_genera: usize) -> (OtuTable, TaxTable) {
    let samples: Vec<String> = (0..n_samples).map(|i| format!("S{i}")).collect();
    let otus: Vec<String> = (0..n_otus).map(|i| format!("asv{i}")).collect();
    let counts: Vec<Vec<f64>> = (0..n_otus)
        .map(|i| {
            (0..n_samples)
                .map(|j| ((i * 31 + j * 17) % 100) as f64)
                .collect()
        })
        .collect();
    let ranks = vec!["Kingdom".to_string(), "Phylum".to_string(), "Genus".to_string()];
    let taxonomy: Vec<Vec<String>> = (0..n_otus)
        .map(|i| {
            vec![
                "Bacteria".to_string(),
                format!("Phy{}", i % (n_genera / 4).max(1)),
                format!("Gen{}", i % n_genera),
            ]
        })
        .collect();
    (
        OtuTable { samples, otus: otus.clone(), counts },
        TaxTable {
            ranks,
            otus,
            taxonomy,
        },
    )
}

fn bench_glom(c: &mut Criterion) {
    let mut group = c.benchmark_group("tax_glom");
    for (n_otus, n_samples, n_genera) in [(500, 50, 80), (2000, 200, 200), (10_000, 500, 500)] {
        let (otu, tax) = fixtures(n_otus, n_samples, n_genera);
        group.bench_with_input(
            BenchmarkId::new("Genus", format!("{n_otus}x{n_samples}/g={n_genera}")),
            &(otu, tax),
            |b, (o, t)| {
                b.iter(|| {
                    let r = tax_glom(o, t, "Genus").unwrap();
                    black_box(r.groups.len())
                })
            },
        );
    }
    group.finish();
}

criterion_group!(benches, bench_glom);
criterion_main!(benches);

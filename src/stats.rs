//! Regional statistics and CSV output.

use crate::grn::{self, N_TRAITS, TRAIT_NAMES};
use crate::world::World;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

pub struct Recorder {
    ts: BufWriter<File>,
    alleles: BufWriter<File>,
    hash_buf: Vec<u64>,
}

impl Recorder {
    pub fn new(dir: &Path) -> io::Result<Self> {
        let mut ts = BufWriter::new(File::create(dir.join("timeseries.csv"))?);
        let mut header = String::from(
            "step,generation,region,temp,pop_size,mean_energy,mean_genome_length,mean_n_genes,mean_gen",
        );
        for name in TRAIT_NAMES {
            header.push_str(&format!(",{name}_mean,{name}_sd"));
        }
        writeln!(ts, "{header}")?;
        let mut alleles = BufWriter::new(File::create(dir.join("alleles.csv"))?);
        writeln!(alleles, "step,generation,region,allele,freq")?;
        Ok(Recorder { ts, alleles, hash_buf: Vec::new() })
    }

    pub fn sample(&mut self, world: &World) -> io::Result<()> {
        let cfg = &world.cfg;
        let nr = cfg.n_regions;
        let all = nr; // index of the whole-population bucket
        let generation = world.mean_generation();

        #[derive(Default, Clone)]
        struct Acc {
            n: usize,
            energy: f64,
            glen: f64,
            ngenes: f64,
            gen: f64,
            sum: [f64; N_TRAITS],
            sumsq: [f64; N_TRAITS],
        }
        let mut acc = vec![Acc::default(); nr + 1];
        // Alleles: haplotype carrier counts per region (BTreeMap keeps output order deterministic).
        let mut counts: BTreeMap<u64, Vec<u32>> = BTreeMap::new();

        for o in &world.orgs {
            let r = world.region_of(o.x);
            for b in [r, all] {
                let a = &mut acc[b];
                a.n += 1;
                a.energy += o.energy;
                a.glen += o.genome_len() as f64;
                a.ngenes += o.n_genes as f64;
                a.gen += o.gen as f64;
                for k in 0..N_TRAITS {
                    a.sum[k] += o.traits[k];
                    a.sumsq[k] += o.traits[k] * o.traits[k];
                }
            }
            for hap in &o.genome {
                self.hash_buf.clear();
                grn::gene_hashes(hap, &mut self.hash_buf);
                self.hash_buf.sort_unstable();
                self.hash_buf.dedup();
                for &hsh in &self.hash_buf {
                    let c = counts.entry(hsh).or_insert_with(|| vec![0; nr + 1]);
                    c[r] += 1;
                    c[all] += 1;
                }
            }
        }

        for (b, a) in acc.iter().enumerate() {
            let (label, temp) = if b == all {
                ("all".to_string(), mean(&world.temp_col))
            } else {
                let cols: Vec<f64> = (0..cfg.width)
                    .filter(|&x| world.region_of(x) == b)
                    .map(|x| world.temp_col[x])
                    .collect();
                (b.to_string(), mean(&cols))
            };
            let n = a.n.max(1) as f64;
            let mut line = format!(
                "{},{:.2},{},{:.4},{},{:.4},{:.2},{:.3},{:.2}",
                world.step,
                generation,
                label,
                temp,
                a.n,
                a.energy / n,
                a.glen / n,
                a.ngenes / n,
                a.gen / n
            );
            for k in 0..N_TRAITS {
                let m = a.sum[k] / n;
                let var = (a.sumsq[k] / n - m * m).max(0.0);
                if a.n == 0 {
                    line.push_str(",,");
                } else {
                    line.push_str(&format!(",{:.5},{:.5}", m, var.sqrt()));
                }
            }
            writeln!(self.ts, "{line}")?;
        }

        // Top alleles by global carrier count (ties broken by hash for determinism).
        let mut top: Vec<(&u64, &Vec<u32>)> = counts.iter().collect();
        top.sort_by(|a, b| b.1[all].cmp(&a.1[all]).then(a.0.cmp(b.0)));
        top.truncate(cfg.top_alleles);
        for (hsh, c) in top {
            for (b, a) in acc.iter().enumerate() {
                let label = if b == all { "all".to_string() } else { b.to_string() };
                let haps = 2 * a.n;
                let freq = if haps == 0 { 0.0 } else { c[b] as f64 / haps as f64 };
                writeln!(
                    self.alleles,
                    "{},{:.2},{},{:016x},{:.5}",
                    world.step, generation, label, hsh, freq
                )?;
            }
        }
        Ok(())
    }

    pub fn flush(&mut self) -> io::Result<()> {
        self.ts.flush()?;
        self.alleles.flush()
    }
}

fn mean(v: &[f64]) -> f64 {
    if v.is_empty() {
        0.0
    } else {
        v.iter().sum::<f64>() / v.len() as f64
    }
}

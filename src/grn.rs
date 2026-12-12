//! Genotype-to-phenotype map: gene parsing and a gene regulatory network.
//!
//! Gene layout after the promoter: `[cis-site 8][product 8][control 4]`.
//! - The product of gene j regulates gene i with weight sign_j * gain_j * affinity(product_j, site_i).
//! - The product of gene i drives trait k with sign_i * gain_i * affinity(product_i, receptor_k).
//! Affinity is sequence similarity above a threshold, so interactions are sparse, graded and mutable;
//! one product may bind many sites/receptors (pleiotropy) and act through cascades (epistasis).

use crate::config::Config;
use crate::genome::{CODING_LEN, GENE_LEN, PROMOTER};
use crate::rng::Rng;

pub const SIG_LEN: usize = 8;
pub const N_TRAITS: usize = 4;
pub const TRAIT_NAMES: [&str; N_TRAITS] =
    ["thermal_opt", "thermal_breadth", "repro_threshold", "dispersal"];
pub const T_OPT: usize = 0;
pub const T_BREADTH: usize = 1;
pub const T_REPRO: usize = 2;
pub const T_DISPERSAL: usize = 3;

#[derive(Clone, Debug)]
pub struct Gene {
    pub site: [u8; SIG_LEN],
    pub product: [u8; SIG_LEN],
    pub sign: f64,
    pub gain: f64,
}

/// Append every gene found in `seq` (non-overlapping, scanning left to right).
pub fn parse_genes(seq: &[u8], out: &mut Vec<Gene>) {
    let mut i = 0;
    while i + GENE_LEN <= seq.len() {
        if seq[i..i + PROMOTER.len()] == PROMOTER {
            out.push(decode(&seq[i + PROMOTER.len()..i + GENE_LEN]));
            i += GENE_LEN;
        } else {
            i += 1;
        }
    }
}

/// Hash (FNV-1a) of each gene's coding sequence: used as an allele identity.
pub fn gene_hashes(seq: &[u8], out: &mut Vec<u64>) {
    let mut i = 0;
    while i + GENE_LEN <= seq.len() {
        if seq[i..i + PROMOTER.len()] == PROMOTER {
            let mut h: u64 = 0xcbf2_9ce4_8422_2325;
            for &b in &seq[i + PROMOTER.len()..i + GENE_LEN] {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
            out.push(h);
            i += GENE_LEN;
        } else {
            i += 1;
        }
    }
}

fn decode(c: &[u8]) -> Gene {
    debug_assert_eq!(c.len(), CODING_LEN);
    let mut site = [0u8; SIG_LEN];
    let mut product = [0u8; SIG_LEN];
    site.copy_from_slice(&c[0..8]);
    product.copy_from_slice(&c[8..16]);
    let sign = if c[16] < 2 { 1.0 } else { -1.0 };
    let g = (c[17] as usize) * 16 + (c[18] as usize) * 4 + c[19] as usize; // 0..=63
    let gain = 1.0 + g as f64 / 63.0 * 7.0;
    Gene { site, product, sign, gain }
}

#[inline]
pub fn affinity(a: &[u8; SIG_LEN], b: &[u8; SIG_LEN], threshold: usize) -> f64 {
    let m = a.iter().zip(b).filter(|(x, y)| x == y).count();
    if m <= threshold {
        0.0
    } else {
        (m - threshold) as f64 / (SIG_LEN - threshold) as f64
    }
}

#[inline]
fn sigmoid(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

/// The fixed "chemistry" shared by all organisms in all runs: receptor and signal signatures.
#[derive(Clone, Debug)]
pub struct Chemistry {
    pub receptors: [[u8; SIG_LEN]; N_TRAITS],
    pub bias_signal: [u8; SIG_LEN],
    pub temp_signal: [u8; SIG_LEN],
}

impl Chemistry {
    pub fn new() -> Self {
        // Independent of the run seed: the laws of chemistry do not change between replicates.
        let mut rng = Rng::new(0x00C4_E315_7A1E);
        let mut sig = || {
            let mut s = [0u8; SIG_LEN];
            for b in s.iter_mut() {
                *b = rng.below(4) as u8;
            }
            s
        };
        let receptors = [sig(), sig(), sig(), sig()];
        let bias_signal = sig();
        let temp_signal = sig();
        Chemistry { receptors, bias_signal, temp_signal }
    }
}

impl Default for Chemistry {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Clone, Debug)]
pub struct Development {
    /// Trait values in [0, 1] before mapping to their ranges.
    pub traits01: [f64; N_TRAITS],
    pub total_expression: f64,
    pub n_genes: usize,
}

/// Run the GRN from x = 0 for `development_steps` synchronous updates and read out the traits.
pub fn develop(genes: &[Gene], chem: &Chemistry, cfg: &Config, temp: f64) -> Development {
    let n = genes.len();
    let th = cfg.binding_threshold;
    let mut w = vec![0.0; n * n]; // w[i*n + j]: effect of gene j on gene i
    let mut input = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            let a = affinity(&genes[j].product, &genes[i].site, th);
            if a > 0.0 {
                w[i * n + j] = genes[j].sign * genes[j].gain * a;
            }
        }
        input[i] = cfg.input_gain * affinity(&chem.bias_signal, &genes[i].site, th);
        if cfg.sense_temperature {
            input[i] += cfg.input_gain * temp * affinity(&chem.temp_signal, &genes[i].site, th);
        }
    }
    let mut x = vec![0.0; n];
    let mut nx = vec![0.0; n];
    for _ in 0..cfg.development_steps {
        for i in 0..n {
            let row = &w[i * n..(i + 1) * n];
            let s: f64 = input[i] + row.iter().zip(&x).map(|(a, b)| a * b).sum::<f64>();
            nx[i] = sigmoid(s);
        }
        std::mem::swap(&mut x, &mut nx);
    }
    let mut traits01 = [0.0; N_TRAITS];
    for (k, t) in traits01.iter_mut().enumerate() {
        let s: f64 = genes
            .iter()
            .zip(&x)
            .map(|(g, xi)| xi * g.sign * g.gain * affinity(&g.product, &chem.receptors[k], th))
            .sum();
        *t = sigmoid(cfg.trait_scale * s);
    }
    Development { traits01, total_expression: x.iter().sum(), n_genes: n }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::random_seq;

    #[test]
    fn finds_planted_genes() {
        let mut rng = Rng::new(9);
        let mut seq = vec![1u8; 200]; // poly-C: no spurious promoters
        let coding = random_seq(&mut rng, CODING_LEN);
        for &p in &[10usize, 100] {
            seq[p..p + 6].copy_from_slice(&PROMOTER);
            seq[p + 6..p + GENE_LEN].copy_from_slice(&coding);
        }
        let mut genes = Vec::new();
        parse_genes(&seq, &mut genes);
        assert_eq!(genes.len(), 2);
        assert_eq!(&genes[0].site[..], &coding[0..8]);
        let mut h = Vec::new();
        gene_hashes(&seq, &mut h);
        assert_eq!(h.len(), 2);
        assert_eq!(h[0], h[1]);
    }

    #[test]
    fn no_genes_gives_midpoint_traits() {
        let d = develop(&[], &Chemistry::new(), &Config::default(), 0.0);
        assert!(d.traits01.iter().all(|&t| (t - 0.5).abs() < 1e-12));
    }

    #[test]
    fn receptor_binding_gene_shifts_trait() {
        let chem = Chemistry::new();
        let cfg = Config::default();
        let g = Gene { site: [0; 8], product: chem.receptors[T_OPT], sign: 1.0, gain: 5.0 };
        let d = develop(&[g], &chem, &cfg, 0.0);
        assert!(d.traits01[T_OPT] > 0.8);
    }

    #[test]
    fn affinity_threshold() {
        let a = [0u8; 8];
        let mut b = [0u8; 8];
        assert_eq!(affinity(&a, &b, 3), 1.0);
        for v in b.iter_mut().take(5) {
            *v = 1;
        }
        assert_eq!(affinity(&a, &b, 3), 0.0); // 3 matches: not above threshold
    }
}

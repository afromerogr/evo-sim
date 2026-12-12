//! Digital DNA: sequences over {0,1,2,3} = {A,C,G,T}; mutation and meiosis.

use crate::config::Config;
use crate::rng::Rng;

/// Promoter motif TATAAA (A=0, C=1, G=2, T=3). A gene starts right after it.
pub const PROMOTER: [u8; 6] = [3, 0, 3, 0, 0, 0];
/// Coding region length: cis-site (8) + product (8) + control (4).
pub const CODING_LEN: usize = 20;
/// Full gene length including the promoter.
pub const GENE_LEN: usize = PROMOTER.len() + CODING_LEN;
/// k-mer length that must match for homologous crossover.
pub const HOMOLOGY_K: usize = 8;

pub fn random_seq(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| rng.below(4) as u8).collect()
}

/// Produce one gamete from a diploid genome: homologous recombination, then mutation.
pub fn meiosis(h0: &[u8], h1: &[u8], cfg: &Config, rng: &mut Rng) -> Vec<u8> {
    let mut g = recombine(h0, h1, cfg, rng);
    mutate(&mut g, cfg, rng);
    g
}

/// Copy one homolog, switching strands at crossovers placed only where both strands share an 8-mer.
pub fn recombine(h0: &[u8], h1: &[u8], cfg: &Config, rng: &mut Rng) -> Vec<u8> {
    let (mut cur, mut other) = if rng.chance(0.5) { (h0, h1) } else { (h1, h0) };
    let n_cross = rng.poisson(cfg.crossover_rate);
    if n_cross == 0 {
        return cur.to_vec();
    }
    // Crossover points as sorted fractions along the strand.
    let mut fracs: Vec<f64> = (0..n_cross).map(|_| rng.f64()).collect();
    fracs.sort_by(|a, b| a.partial_cmp(b).unwrap());

    let mut out = Vec::with_capacity(cur.len().max(other.len()));
    let mut pos = 0usize; // copy position in `cur`
    for f in fracs {
        if cur.len() < HOMOLOGY_K * 2 || other.len() < HOMOLOGY_K * 2 {
            break;
        }
        let i = ((f * cur.len() as f64) as usize).max(pos).min(cur.len() - HOMOLOGY_K);
        let kmer = &cur[i..i + HOMOLOGY_K];
        let j0 = (i as f64 * other.len() as f64 / cur.len() as f64) as usize;
        if let Some(j) = find_homolog(other, kmer, j0, cfg.homology_window) {
            out.extend_from_slice(&cur[pos..i]);
            pos = j;
            std::mem::swap(&mut cur, &mut other);
        }
    }
    out.extend_from_slice(&cur[pos..]);
    out
}

/// Search outward from `center` (±window) for `kmer` in `seq`; nearest match wins.
fn find_homolog(seq: &[u8], kmer: &[u8], center: usize, window: usize) -> Option<usize> {
    let last = seq.len().checked_sub(kmer.len())?;
    let center = center.min(last);
    for d in 0..=window {
        if d <= center && &seq[center - d..center - d + kmer.len()] == kmer {
            return Some(center - d);
        }
        if d > 0 && center + d <= last && &seq[center + d..center + d + kmer.len()] == kmer {
            return Some(center + d);
        }
    }
    None
}

/// Apply point mutations, small indels, segmental duplication and deletion.
pub fn mutate(seq: &mut Vec<u8>, cfg: &Config, rng: &mut Rng) {
    // Point substitutions: number ~ Poisson(L * mu).
    let n_point = rng.poisson(seq.len() as f64 * cfg.point_mutation_rate);
    for _ in 0..n_point {
        if seq.is_empty() {
            break;
        }
        let p = rng.below(seq.len());
        seq[p] = ((seq[p] as usize + 1 + rng.below(3)) % 4) as u8;
    }

    // Small indel.
    if rng.chance(cfg.indel_rate) {
        let len = 1 + rng.below(10);
        if rng.chance(0.5) {
            if seq.len() + len <= cfg.max_genome_length {
                let p = rng.below(seq.len() + 1);
                let ins = random_seq(rng, len);
                seq.splice(p..p, ins);
            }
        } else if seq.len() >= cfg.min_genome_length + len {
            let p = rng.below(seq.len() - len + 1);
            seq.drain(p..p + len);
        }
    }

    // Segmental duplication (tandem half the time, otherwise inserted at a random site).
    if rng.chance(cfg.duplication_rate) && seq.len() >= 20 {
        let len = (20 + rng.below(181)).min(seq.len());
        if seq.len() + len <= cfg.max_genome_length {
            let src = rng.below(seq.len() - len + 1);
            let copy: Vec<u8> = seq[src..src + len].to_vec();
            let dest = if rng.chance(0.5) { src + len } else { rng.below(seq.len() + 1) };
            seq.splice(dest..dest, copy);
        }
    }

    // Segmental deletion.
    if rng.chance(cfg.deletion_rate) {
        let len = 20 + rng.below(181);
        if seq.len() >= cfg.min_genome_length + len {
            let p = rng.below(seq.len() - len + 1);
            seq.drain(p..p + len);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identical_homologs_recombine_to_same() {
        let cfg = Config { crossover_rate: 5.0, ..Config::default() };
        let mut rng = Rng::new(1);
        let a = random_seq(&mut rng, 500);
        for _ in 0..100 {
            assert_eq!(recombine(&a, &a, &cfg, &mut rng), a);
        }
    }

    #[test]
    fn recombination_mixes_homologs_at_homologous_points() {
        let cfg = Config { crossover_rate: 1.0, ..Config::default() };
        let mut rng = Rng::new(2);
        let a = random_seq(&mut rng, 600);
        // b = a with a 30-base insertion and scattered substitutions: homologous but not identical.
        let mut b = a.clone();
        for p in (0..600).step_by(37) {
            b[p] = (b[p] + 1) % 4;
        }
        b.splice(300..300, random_seq(&mut rng, 30));
        let mut mixed = 0;
        for _ in 0..500 {
            let g = recombine(&a, &b, &cfg, &mut rng);
            // A homologous crossover yields a length of either 600 or 630.
            assert!(g.len() == 600 || g.len() == 630, "len {}", g.len());
            if g != a && g != b {
                mixed += 1;
            }
        }
        assert!(mixed > 100, "only {} recombinants", mixed);
    }

    #[test]
    fn unrelated_homologs_rarely_cross() {
        let cfg = Config { crossover_rate: 1.0, ..Config::default() };
        let mut rng = Rng::new(3);
        let a = random_seq(&mut rng, 500);
        let b = random_seq(&mut rng, 500);
        let mut mixed = 0;
        for _ in 0..500 {
            let g = recombine(&a, &b, &cfg, &mut rng);
            if g != a && g != b {
                mixed += 1;
            }
        }
        assert!(mixed < 25, "{} crossovers between unrelated sequences", mixed);
    }

    #[test]
    fn mutation_respects_length_bounds() {
        let cfg = Config {
            indel_rate: 1.0,
            duplication_rate: 1.0,
            deletion_rate: 1.0,
            min_genome_length: 100,
            max_genome_length: 400,
            ..Config::default()
        };
        let mut rng = Rng::new(4);
        let mut s = random_seq(&mut rng, 200);
        for _ in 0..2000 {
            mutate(&mut s, &cfg, &mut rng);
            assert!(s.len() >= 100 && s.len() <= 400);
            assert!(s.iter().all(|&b| b < 4));
        }
    }
}

//! The spatial world and its ecology. There is no fitness function: organisms live or die by
//! their energy budget, and reproduce only if they have the energy and find a mate nearby.

use crate::config::Config;
use crate::genome::{self, GENE_LEN, PROMOTER};
use crate::grn::{self, Chemistry, Gene, N_TRAITS, T_BREADTH, T_DISPERSAL, T_OPT, T_REPRO};
use crate::rng::Rng;

#[derive(Clone, Debug)]
pub struct Organism {
    /// Unique, never reused (bookkeeping only; consumes no randomness).
    pub id: u64,
    pub genome: [Vec<u8>; 2],
    pub x: usize,
    pub y: usize,
    pub energy: f64,
    pub age: u32,
    pub gen: u64,
    /// Maternal lineage: the id of the founder this organism descends from through the parent that
    /// initiated each mating (like mitochondrial DNA). Bookkeeping only; consumes no randomness.
    pub lineage: u64,
    /// Trait values mapped to their biological ranges (see `grn::TRAIT_NAMES`).
    pub traits: [f64; N_TRAITS],
    /// Peak thermal efficiency implied by breadth (specialist–generalist trade-off).
    pub peak_eff: f64,
    /// Energy paid per step (basal + genome + expression).
    pub upkeep: f64,
    pub n_genes: usize,
    pub alive: bool,
}

impl Organism {
    pub fn genome_len(&self) -> usize {
        self.genome[0].len() + self.genome[1].len()
    }

    /// Fraction of maximal intake achieved at temperature `t` (thermal performance curve).
    #[inline]
    pub fn efficiency(&self, t: f64) -> f64 {
        let d = t - self.traits[T_OPT];
        let s = self.traits[T_BREADTH];
        self.peak_eff * (-(d * d) / (2.0 * s * s)).exp()
    }
}

/// Develop a new organism from its genome.
fn build_organism(
    id: u64,
    genome: [Vec<u8>; 2],
    x: usize,
    y: usize,
    energy: f64,
    gen: u64,
    lineage: u64,
    cfg: &Config,
    chem: &Chemistry,
    temp: f64,
    buf: &mut Vec<Gene>,
) -> Organism {
    buf.clear();
    grn::parse_genes(&genome[0], buf);
    grn::parse_genes(&genome[1], buf);
    let dev = grn::develop(buf, chem, cfg, temp);
    let lerp = |t: f64, lo: f64, hi: f64| lo + t * (hi - lo);
    let t = dev.traits01;
    let traits = [
        lerp(t[T_OPT], cfg.thermal_opt_min, cfg.thermal_opt_max),
        lerp(t[T_BREADTH], cfg.breadth_min, cfg.breadth_max),
        lerp(t[T_REPRO], cfg.repro_threshold_min, cfg.repro_threshold_max),
        lerp(t[T_DISPERSAL], 0.0, cfg.dispersal_max),
    ];
    let peak_eff = (cfg.breadth_min / traits[T_BREADTH]).powf(cfg.breadth_tradeoff);
    let upkeep = cfg.basal_metabolism
        + cfg.cost_per_base * (genome[0].len() + genome[1].len()) as f64
        + cfg.expression_cost * dev.total_expression;
    Organism {
        id,
        genome,
        x,
        y,
        energy,
        age: 0,
        gen,
        lineage,
        traits,
        peak_eff,
        upkeep,
        n_genes: dev.n_genes,
        alive: true,
    }
}

pub struct World {
    pub cfg: Config,
    pub rng: Rng,
    pub chem: Chemistry,
    pub resource: Vec<f64>,
    /// Temperature of each column x.
    pub temp_col: Vec<f64>,
    pub orgs: Vec<Organism>,
    pub step: u64,
    next_id: u64,
    gene_buf: Vec<Gene>,
    // Scratch buffers reused every step.
    order: Vec<usize>,
    cell_start: Vec<usize>,
    cell_items: Vec<usize>,
    candidates: Vec<usize>,
}

impl World {
    pub fn new(cfg: Config, seed: u64) -> Self {
        let mut rng = Rng::new(seed);
        let chem = Chemistry::new();
        let (w, h) = (cfg.width, cfg.height);
        let temp_col: Vec<f64> = (0..w)
            .map(|x| cfg.temp_min + (cfg.temp_max - cfg.temp_min) * x as f64 / (w - 1) as f64)
            .collect();
        let mut gene_buf = Vec::new();

        // Find a viable ancestor: random DNA with planted genes, accepted if it can sustain itself
        // at the centre of the gradient (otherwise every run would start by going extinct).
        let t_mid = 0.5 * (cfg.temp_min + cfg.temp_max);
        let slot = cfg.ancestor_length / cfg.ancestor_genes.max(1);
        let mut ancestor = None;
        for _ in 0..100_000 {
            let mut seq = genome::random_seq(&mut rng, cfg.ancestor_length);
            for g in 0..cfg.ancestor_genes {
                let p = g * slot + rng.below(slot - GENE_LEN + 1);
                seq[p..p + PROMOTER.len()].copy_from_slice(&PROMOTER);
            }
            let o = build_organism(
                0,
                [seq.clone(), seq.clone()],
                0,
                0,
                0.0,
                0,
                0,
                &cfg,
                &chem,
                t_mid,
                &mut gene_buf,
            );
            let intake = cfg.max_intake * o.efficiency(t_mid);
            if intake >= 1.5 * o.upkeep && o.traits[T_DISPERSAL] <= 0.5 * cfg.dispersal_max {
                ancestor = Some(seq);
                break;
            }
        }
        let ancestor = ancestor.expect("no viable ancestor found: check energetics in config");

        let span = ((cfg.founder_spread * w as f64).round() as usize).clamp(1, w);
        let x0 = (w - span) / 2;
        let mut orgs = Vec::with_capacity(cfg.n_founders * 2);
        for id in 0..cfg.n_founders as u64 {
            let mut h0 = ancestor.clone();
            let mut h1 = ancestor.clone();
            genome::mutate(&mut h0, &cfg, &mut rng);
            genome::mutate(&mut h1, &cfg, &mut rng);
            let x = x0 + rng.below(span);
            let y = rng.below(h);
            orgs.push(build_organism(
                id,
                [h0, h1],
                x,
                y,
                cfg.founder_energy,
                0,
                id,
                &cfg,
                &chem,
                temp_col[x],
                &mut gene_buf,
            ));
        }

        World {
            resource: vec![cfg.resource_max; w * h],
            temp_col,
            orgs,
            step: 0,
            next_id: cfg.n_founders as u64,
            gene_buf,
            order: Vec::new(),
            cell_start: vec![0; w * h + 1],
            cell_items: Vec::new(),
            candidates: Vec::new(),
            rng,
            chem,
            cfg,
        }
    }

    pub fn mean_generation(&self) -> f64 {
        if self.orgs.is_empty() {
            return 0.0;
        }
        self.orgs.iter().map(|o| o.gen as f64).sum::<f64>() / self.orgs.len() as f64
    }

    /// Number of distinct maternal lineages alive, and the most common one with its count.
    pub fn lineage_counts(&self) -> (usize, u64, usize) {
        let mut ids: Vec<u64> = self.orgs.iter().map(|o| o.lineage).collect();
        ids.sort_unstable();
        let (mut distinct, mut best, mut best_n, mut i) = (0, 0, 0, 0);
        while i < ids.len() {
            let mut j = i;
            while j < ids.len() && ids[j] == ids[i] {
                j += 1;
            }
            distinct += 1;
            if j - i > best_n {
                best_n = j - i;
                best = ids[i];
            }
            i = j;
        }
        (distinct, best, best_n)
    }

    pub fn region_of(&self, x: usize) -> usize {
        x * self.cfg.n_regions / self.cfg.width
    }

    /// Advance one time step.
    pub fn step(&mut self) {
        self.step += 1;
        let World {
            cfg,
            rng,
            chem,
            resource,
            temp_col,
            orgs,
            next_id,
            gene_buf,
            order,
            cell_start,
            cell_items,
            candidates,
            ..
        } = self;
        let (w, h) = (cfg.width, cfg.height);

        // 1. Resource regrowth.
        for r in resource.iter_mut() {
            *r += cfg.resource_regrowth * (cfg.resource_max - *r);
        }

        // 2. Movement, feeding, metabolism, ageing, death — in random order.
        order.clear();
        order.extend(0..orgs.len());
        rng.shuffle(order);
        for &i in order.iter() {
            let o = &mut orgs[i];
            if rng.chance(o.traits[T_DISPERSAL]) {
                let dx = rng.below(3) as isize - 1;
                let dy = rng.below(3) as isize - 1;
                if dx != 0 || dy != 0 {
                    let nx = o.x as isize + dx;
                    if nx >= 0 && (nx as usize) < w {
                        o.x = nx as usize;
                        o.y = (o.y as isize + dy).rem_euclid(h as isize) as usize;
                        o.energy -= cfg.move_cost;
                    }
                }
            }
            let cell = o.y * w + o.x;
            let take = (cfg.max_intake * o.efficiency(temp_col[o.x])).min(resource[cell]);
            resource[cell] -= take;
            o.energy += take - o.upkeep;
            o.age += 1;
            if o.energy <= 0.0 || o.age > cfg.max_age || rng.chance(cfg.extrinsic_mortality) {
                o.alive = false;
            }
        }
        orgs.retain(|o| o.alive);

        // 3. Spatial index (counting sort by cell).
        cell_start.iter_mut().for_each(|c| *c = 0);
        for o in orgs.iter() {
            cell_start[o.y * w + o.x + 1] += 1;
        }
        for c in 1..cell_start.len() {
            cell_start[c] += cell_start[c - 1];
        }
        cell_items.clear();
        cell_items.resize(orgs.len(), 0);
        let mut fill = cell_start.clone();
        for (idx, o) in orgs.iter().enumerate() {
            let c = o.y * w + o.x;
            cell_items[fill[c]] = idx;
            fill[c] += 1;
        }

        // 4. Sexual reproduction: initiator needs energy >= its own threshold and a mature mate nearby.
        order.clear();
        order.extend(0..orgs.len());
        rng.shuffle(order);
        let mut births = Vec::new();
        for &i in order.iter() {
            let (ox, oy) = (orgs[i].x, orgs[i].y);
            if orgs[i].age < cfg.maturity_age || orgs[i].energy < orgs[i].traits[T_REPRO] {
                continue;
            }
            candidates.clear();
            for dy in -1isize..=1 {
                for dx in -1isize..=1 {
                    let nx = ox as isize + dx;
                    if nx < 0 || nx as usize >= w {
                        continue;
                    }
                    let ny = (oy as isize + dy).rem_euclid(h as isize) as usize;
                    let c = ny * w + nx as usize;
                    for &j in &cell_items[cell_start[c]..cell_start[c + 1]] {
                        if j != i && orgs[j].age >= cfg.maturity_age {
                            candidates.push(j);
                        }
                    }
                }
            }
            if candidates.is_empty() {
                continue;
            }
            let m = candidates[rng.below(candidates.len())];
            let g0 = genome::meiosis(&orgs[i].genome[0], &orgs[i].genome[1], cfg, rng);
            let g1 = genome::meiosis(&orgs[m].genome[0], &orgs[m].genome[1], cfg, rng);
            let invest = orgs[i].energy * cfg.offspring_energy_frac;
            orgs[i].energy -= invest;
            // Offspring lands in the parent's cell or a neighbouring one.
            let bx = (ox as isize + rng.below(3) as isize - 1).clamp(0, w as isize - 1) as usize;
            let by = (oy as isize + rng.below(3) as isize - 1).rem_euclid(h as isize) as usize;
            let gen = orgs[i].gen.max(orgs[m].gen) + 1;
            births.push(build_organism(
                *next_id,
                [g0, g1],
                bx,
                by,
                invest * cfg.birth_efficiency,
                gen,
                orgs[i].lineage,
                cfg,
                chem,
                temp_col[bx],
                gene_buf,
            ));
            *next_id += 1;
        }
        orgs.extend(births);
    }
}

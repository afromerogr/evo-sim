# evo-sim — ecological digital evolution simulator

Research-grade digital evolution: Rust core (zero dependencies), Python/matplotlib only for plots.

## Principles (do not violate)
- **No explicit fitness function.** Reproductive success emerges from ecology: energy gathered from local
  resources, metabolic costs paid, survival, finding a mate. Never add code that scores organisms.
- **Real genomes.** Diploid digital DNA (bases 0–3 = A,C,G,T). Traits come from a gene regulatory network
  (GRN) decoded from the sequence, so epistasis and pleiotropy arise from the encoding, not by fiat.
- **Sexual reproduction** with homologous recombination; point mutations, small indels, segmental
  duplication and deletion.
- **Finite populations on a 2D grid** with a temperature gradient → drift and local adaptation.
- **Reproducible.** Config file + seed fully determine a run. One RNG stream (xoshiro256**, own
  implementation — no crates, so results never change with a dependency upgrade). Never iterate a HashMap
  where order can affect RNG draws or output.

## Commands
```
cargo run --release -- --seed 1                       # full run, config/default.toml
cargo run --release -- --seed 1 --generations 200     # quick run
cargo run --release -- --seed 2 --config my.toml --out output/test
cargo run --release -- --seed 1 --generations 300 --snapshots 10 --out output/seed1-view
cargo test
python3 scripts/plot_divergence.py output/seed1       # -> output/seed1/divergence.png
scripts/view.sh [SEED] [GENERATIONS] [EVERY]          # sim + http.server + open 3D viewer
```

## Model

**World.** Grid W×H. Temperature T(x) is linear in x from `temp_min` to `temp_max`; y wraps (torus),
x has hard edges. Each cell has resource R regrowing `R += regrowth·(Rmax − R)` each step.

**Genome.** Two haplotypes (`Vec<u8>`). A gene = promoter motif `TATAAA` followed by a 20-base coding
region `[cis-site 8][product 8][control 4]`. Genes do not overlap; scanning resumes after a gene.
Everything else is non-coding (but still costs energy per base and is raw material for new genes).
Genes from both haplotypes are expressed together (dosage; dominance emerges).

**GRN.** Nodes = genes. Inputs: a constant signal (and optionally local temperature, `sense_temperature`).
Weight j→i = sign_j · gain_j · affinity(product_j, site_i); affinity = max(0, matches − θ)/(8 − θ)
over 8 positions. The control field encodes sign (1 base) and gain (3 bases). Development iterates
x ← sigmoid(W·x + input + basal) for a fixed number of steps from x = 0 at birth.
Trait k has a fixed receptor signature; trait_k = sigmoid(Σ_i x_i·sign_i·gain_i·affinity(product_i,
receptor_k)) mapped to its range. A product can bind several sites/receptors → pleiotropy; regulatory
cascades → epistasis.

**Traits.**
| trait | range | ecological role |
|---|---|---|
| thermal_opt | [−1.5, 1.5] | centre of the thermal performance curve |
| thermal_breadth | [σmin, σmax] | wider = generalist but lower peak: eff = (σmin/σ)^α·exp(−(T−Topt)²/2σ²) |
| repro_threshold | [min, max] energy | life history: energy needed before reproducing |
| dispersal | [0, max] prob/step | movement; each move costs energy |

**Step.** resources regrow → organisms in shuffled order: move (maybe), feed (take up to
`max_intake·eff` from the cell — competition by depletion), pay metabolism (basal + per-base +
per-expression), age, die (energy ≤ 0, age > max_age, extrinsic mortality) → reproduction: mature
organisms with energy ≥ own threshold pick a random mature mate in own or Moore-neighbour cells
(no selfing), pay `offspring_energy_frac` of their energy to the offspring, which is born in a
random neighbouring cell.

**Meiosis.** Gamete starts as a random homolog; crossovers ~ Poisson(λ). A crossover picks a point on the
current strand and searches a window around the proportional position on the other homolog for the same
8-mer (homology); none found → no crossover. Then mutations: point (per base), small indel (1–10 bases),
segmental duplication (copy 20–200 bases elsewhere), segmental deletion. Length is clamped.

**Founders.** One ancestral haplotype (random DNA + `ancestor_genes` planted promoters), resampled until
it can sustain itself at the gradient centre. Founders are independently mutated diploid copies placed in
the central `founder_spread` fraction of the grid, so the gradient is colonised by range expansion.

**Generations.** Offspring gen = max(parents' gen) + 1. The run stops when the mean gen of the living
population reaches `target_generations` or at `max_steps`.

**Outputs** (`output/seed<N>/`): `config_used.toml`, `timeseries.csv` (per region and `all`: pop size,
temperature, energy, genome length, gene count, mean & sd of each trait), `alleles.csv` (long format).
An *allele* is a distinct gene coding sequence (20 bases, hashed); the 20 most common per sample are
reported by region. This is homology-free: a mutated gene becomes a new allele. Regions = `n_regions`
equal bands along x.

## Results so far (seed 1, default config)
5,000 generations ≈ 48.6k steps, ~48 s; population ≈ 11k, all regions occupied. Regional mean thermal
optimum tracks local temperature within 0.01 after ~100 generations (range expansion). Also emergent:
genome streamlining (800 → ~330 bases, 16 → ~6 genes), dispersal collapse (0.25 → 0.014), earlier
reproduction (threshold 24 → 13). Two runs with the same seed are byte-identical.

## Known limitations / next modelling issues
- Thermal breadth runs to its lower bound (`breadth_min`): the environment is constant in time, so
  specialisation has no cost. Needs temporal variation (seasons, noise) to make the trade-off bite.
- Adaptation is fast (strong selection, large mutational target in the gain bits); the long-run
  dynamics are mostly drift / mutation–selection balance around the optimum.
- Alleles are whole gene sequences (homology-free); no F_ST, no neutral markers yet.
- Mating is random among mature neighbours (no mate choice, no male cost); the initiator pays offspring cost.

## Code layout
- `src/main.rs` — CLI, run loop
- `src/rng.rs` — xoshiro256** + splitmix64, distributions
- `src/config.rs` — Config with defaults + TOML-subset parser (`key = value`, `[section]` ignored)
- `src/genome.rs` — sequence ops, mutation, meiosis
- `src/grn.rs` — gene parsing, development, traits
- `src/world.rs` — grid, organisms, ecology step
- `src/stats.rs` — region statistics, CSV writers
- `src/snapshot.rs` — `--snapshots N`: column-array JSON per snapshot + `snapshots/index.json`
  (rewritten after each snapshot; organisms carry a stable `id` so the viewer can interpolate)
- `viewer/index.html` — three.js (CDN) viewer; `scripts/view.sh` runs it
- `scripts/plot_divergence.py` — figures (csv + numpy + matplotlib only)

## Plan / roadmap
- [x] v0.1: everything above; seed 1 runs 5,000 generations; divergence plot.
- [ ] Neutral marker loci / proper homology tracking for F_ST and allele trajectories.
- [ ] Lineage / phylogeny recording.
- [ ] Temporal environmental change, multiple resources, predation.
- [ ] Parallel replicate runner + summary statistics across seeds.

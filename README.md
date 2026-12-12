# evo-sim

A digital evolution simulator that tries to stay close to real biological evolution. The core is
written in Rust with no dependencies; Python (matplotlib) is used only for plots.

Organisms live on a 2D grid with a temperature gradient. Each one has a diploid DNA sequence, and its
traits come from a gene regulatory network decoded from that sequence. Nothing scores organisms:
they gather energy, pay for staying alive, and reproduce sexually if they can. Whatever survives and
reproduces is what evolves.

![Regional thermal optimum diverging along the temperature gradient, seed 1](docs/divergence.png)

## Design principles

- **No explicit fitness function.** Fitness emerges from ecology. Organisms take energy from
  resources in their cell, at a rate set by how well their thermal tolerance matches the local
  temperature. They pay metabolic costs (a fixed cost, a cost per base of DNA, a cost per unit of gene
  activity and a cost per move), die when energy runs out, and need both enough energy and a mate
  nearby to reproduce.
- **Real genomes.** Each organism carries two copies of a sequence over A, C, G, T. A gene is a
  promoter motif (`TATAAA`) followed by a binding site, a product and a control region. Gene products
  regulate other genes and four traits through sequence similarity, so one gene can affect several
  others (pleiotropy) and genes interact through regulatory cascades (epistasis).
- **Sexual reproduction with realistic mutation.** Meiosis crosses over only where both chromosomes
  share an 8-base stretch (homology). Gametes then receive point mutations, small insertions and
  deletions, segmental duplications and segmental deletions.
- **Finite populations in space.** A grid with a temperature gradient along x, so drift, gene flow
  and local adaptation can all happen.
- **Reproducible.** A config file and a seed fully determine a run. The random-number generator
  (xoshiro256\*\*) is implemented in the crate, so results do not change when dependencies update.
  The same seed gives byte-identical output.

The four evolving traits are thermal optimum, thermal breadth (generalists have a lower peak),
reproduction energy threshold and dispersal probability. The full model description is in
[CLAUDE.md](CLAUDE.md).

## Build and run

Requires a recent stable Rust toolchain.

```sh
cargo run --release -- --seed 1                      # full run with config/default.toml
cargo run --release -- --seed 1 --generations 200    # quick run
cargo run --release -- --seed 2 --config my.toml --out output/test
cargo test
```

Options: `--seed N` (default 1), `--config FILE` (default `config/default.toml`), `--out DIR`
(default `output/seed<N>`), `--generations G` (overrides `target_generations`), `--quiet`.

Every parameter is documented in [`config/default.toml`](config/default.toml). Each run writes into
its output directory:

| file | contents |
|---|---|
| `config_used.toml` | the exact parameters and seed of the run |
| `timeseries.csv` | per region and overall: population size, temperature, energy, genome length, gene count, mean and SD of each trait |
| `alleles.csv` | frequency by region of the most common alleles (an allele is a distinct gene coding sequence) |

Regions are equal-width bands along the gradient (5 by default).

## Make the plot

Requires Python 3 with numpy and matplotlib.

```sh
python3 scripts/plot_divergence.py output/seed1    # writes output/seed1/divergence.png
```

`--zoom G` sets how many generations the early-phase panel shows (default 300).

## 3D viewer

Watch a run in the browser: the grid is a 3D terrain colored by temperature (blue cold, red hot), and
its height shows the food left in each cell. Organisms are glowing blobs colored by their thermal
optimum and sized by stored energy, animated smoothly between snapshots.

```sh
scripts/view.sh               # seed 1, first 300 generations (the colonization), opens your browser
scripts/view.sh 7 500 20      # seed 7, 500 generations, a snapshot every 20 steps
```

The script runs the simulation with `--snapshots`, serves the repository with
`python3 -m http.server` on 127.0.0.1 and opens `viewer/index.html`. three.js is loaded from a CDN,
so the browser needs internet access. Controls: drag to orbit, right-drag to pan, scroll to zoom,
space or the button to play/pause, a speed slider and a timeline.

Snapshots can also be written by any run: `--snapshots N` saves compact JSON every N steps to
`<out>/snapshots/` (positions, thermal optimum, energy and genome length per organism, plus the food
grid). They never change the simulation's results. A full 5,000-generation run every 50 steps is about
270 MB, so prefer short runs or a large N.

## Results: seed 1, default config

- The run reaches 5,000 generations (about 48,600 steps) in roughly 48 seconds on one core. The
  population levels off around 11,000 individuals, with every region occupied.
- Founders start in the centre of the gradient. As the population spreads outward, each region's
  mean thermal optimum moves to its local temperature: the coldest band goes from 0 to −0.81 and the
  hottest from 0 to +0.81, mostly within the first 100 generations. Every band ends within 0.01 of its
  local temperature.
- Other changes emerge without being scored: genomes shrink from about 800 to 330 bases and from 16 to
  6 genes, dispersal falls from 0.25 to 0.014, and the reproduction threshold drops from 24 to 13.

## Known limitations

- Thermal breadth evolves to its lower bound because the environment never changes over time, so
  specialising costs nothing. Temporal variation is the next step.
- Adaptation is fast; after about generation 100 the dynamics are mostly drift and
  mutation–selection balance around the optimum.
- Alleles are whole gene sequences without tracked ancestry, so F_ST and neutral-marker analyses are
  not available yet.

## License

[MIT](LICENSE) © 2026 Andrés Romero

### Primer-style viewer

A few big blobs with eyes that hop, pop into existence and melt away, on a stage tinted cold to hot.
About 1 in 100 organisms is shown (`?sample=K` to change), always the same ones while they live.
"Follow a blob" puts the camera on one organism.

```sh
VIEWER=primer scripts/view.sh                       # first 300 generations
UNTIL=fixation VIEWER=primer scripts/view.sh        # until one founder line takes over (~3 min to simulate)
python3 scripts/bake_primer.py output/seed1-view viewer/data.json   # optional: a self-contained copy
```

While it plays, captions name what is happening in evolutionary-biology terms (die-off, bottleneck, range
expansion, local adaptation, cline, genome streamlining, lineage sorting, fixation…) and a field-notes
panel logs each event. At the end (or with **Summary**) an executive summary lists what changed and the
likely reasons, with a Copy button. "Color: lineage" colors blobs by founder instead of temperature.

### Stop conditions

`--until fixation` stops the run once every organism descends from a single founder through its maternal
line (each newborn inherits the lineage of the parent that initiated mating, like mitochondrial DNA; this
label never affects fitness). The generation and step caps still apply. `--sparse` thins snapshots out
as a long run goes on. Snapshot indexes now carry whole-population stats per snapshot (`"stats"`),
which the viewer narrates.

## Where this is going

The goal is a series of Primer-style videos, each built around one question with a surprising answer.
Next: a seasons experiment (does a temperature that changes over time favor generalists or wanderers?),
then speciation (can a gradient split one species into two once mate choice or hybrid costs exist?), more
seeds per experiment, and visual polish such as showing mating and smarter camera moves. Details and
results so far are in [CLAUDE.md](CLAUDE.md).

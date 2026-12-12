//! evo-sim: ecological digital evolution. See CLAUDE.md for the model.

pub mod config;
pub mod genome;
pub mod grn;
pub mod rng;
pub mod snapshot;
pub mod stats;
pub mod world;

use config::Config;
use snapshot::SnapshotWriter;
use stats::Recorder;
use std::io;
use std::path::Path;
use std::time::Instant;
use world::World;

/// When a run stops (besides extinction and the generation / step caps, which always apply).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Until {
    /// Run to `target_generations` (or `max_steps`).
    Generations,
    /// Stop as soon as every living organism shares one maternal lineage (one founder's line fixed).
    Fixation,
}

/// Why a run ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EndReason {
    Generations,
    MaxSteps,
    Extinction,
    Fixation,
}

impl EndReason {
    pub fn as_str(self) -> &'static str {
        match self {
            EndReason::Generations => "generations",
            EndReason::MaxSteps => "max_steps",
            EndReason::Extinction => "extinction",
            EndReason::Fixation => "fixation",
        }
    }
}

#[derive(Debug, Clone)]
pub struct RunOptions {
    /// Write viewer snapshots every this many steps (0 = none).
    pub snapshot_every: u64,
    /// Thin snapshots out as the run gets longer (interval grows to step / 100 for every = 10), so a
    /// run of 100k+ steps stays a few hundred files. The viewer shows that as fast-forward.
    pub snapshot_sparse: bool,
    pub until: Until,
}

#[derive(Debug, Clone)]
pub struct RunSummary {
    pub steps: u64,
    pub mean_generation: f64,
    pub final_pop: usize,
    pub extinct: bool,
    pub end: EndReason,
}

/// Run one simulation, writing `config_used.toml`, `timeseries.csv` and `alleles.csv` into `out`.
/// If `snapshot_every > 0`, also write viewer snapshots to `out/snapshots/` every that many steps
/// (snapshots only read the world: they never change the simulation's results).
pub fn run(cfg: Config, seed: u64, out: &Path, verbose: bool, snapshot_every: u64) -> io::Result<RunSummary> {
    let opts = RunOptions { snapshot_every, snapshot_sparse: false, until: Until::Generations };
    run_with(cfg, seed, out, verbose, &opts)
}

/// Like [`run`], with a stop condition and snapshot spacing options.
pub fn run_with(cfg: Config, seed: u64, out: &Path, verbose: bool, opts: &RunOptions) -> io::Result<RunSummary> {
    let snapshot_every = opts.snapshot_every;
    std::fs::create_dir_all(out)?;
    std::fs::write(
        out.join("config_used.toml"),
        format!("# evo-sim {} configuration used for this run\n# seed = {}\n\n{}",
            env!("CARGO_PKG_VERSION"), seed, cfg.to_toml()),
    )?;
    let start = Instant::now();
    let mut world = World::new(cfg, seed);
    let mut rec = Recorder::new(out)?;
    rec.sample(&world)?;
    let mut snaps = if snapshot_every > 0 {
        let until = match opts.until {
            Until::Generations => "generations",
            Until::Fixation => "fixation",
        };
        let mut w = SnapshotWriter::new(out, snapshot_every, opts.snapshot_sparse, seed, until)?;
        w.write(&world)?;
        Some(w)
    } else {
        None
    };
    let interval = world.cfg.sample_interval;
    let mut extinct = false;
    let mut end = EndReason::Generations;
    loop {
        world.step();
        let pop = world.orgs.len();
        let gen = world.mean_generation();
        // Checking fixation costs a sort of the population, so only every 50 steps.
        let fixed = opts.until == Until::Fixation && world.step % 50 == 0 && pop > 0 && world.lineage_counts().0 == 1;
        let done = if pop == 0 {
            end = EndReason::Extinction;
            true
        } else if fixed {
            end = EndReason::Fixation;
            true
        } else if gen >= world.cfg.target_generations {
            end = EndReason::Generations;
            true
        } else if world.step >= world.cfg.max_steps {
            end = EndReason::MaxSteps;
            true
        } else {
            false
        };
        if world.step % interval == 0 || done {
            rec.sample(&world)?;
        }
        if let Some(w) = snaps.as_mut() {
            if done {
                w.write_final(&world, end.as_str())?;
            } else if w.due(world.step) {
                w.write(&world)?;
            }
        }
        if verbose && world.step % 1000 == 0 {
            let lin = if opts.until == Until::Fixation {
                format!("  lineages {:>5}", world.lineage_counts().0)
            } else {
                String::new()
            };
            eprintln!("step {:>7}  gen {:>8.1}  pop {:>6}{lin}  {:>6.1}s",
                world.step, gen, pop, start.elapsed().as_secs_f64());
        }
        if pop == 0 {
            extinct = true;
        }
        if done {
            break;
        }
    }
    rec.flush()?;
    let summary = RunSummary {
        steps: world.step,
        mean_generation: world.mean_generation(),
        final_pop: world.orgs.len(),
        extinct,
        end,
    };
    if verbose {
        eprintln!("finished: {:?} in {:.1}s -> {}", summary, start.elapsed().as_secs_f64(), out.display());
    }
    Ok(summary)
}

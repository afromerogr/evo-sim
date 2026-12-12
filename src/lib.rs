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

#[derive(Debug, Clone)]
pub struct RunSummary {
    pub steps: u64,
    pub mean_generation: f64,
    pub final_pop: usize,
    pub extinct: bool,
}

/// Run one simulation, writing `config_used.toml`, `timeseries.csv` and `alleles.csv` into `out`.
/// If `snapshot_every > 0`, also write viewer snapshots to `out/snapshots/` every that many steps
/// (snapshots only read the world: they never change the simulation's results).
pub fn run(cfg: Config, seed: u64, out: &Path, verbose: bool, snapshot_every: u64) -> io::Result<RunSummary> {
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
        let mut w = SnapshotWriter::new(out, snapshot_every, seed)?;
        w.write(&world)?;
        Some(w)
    } else {
        None
    };
    let interval = world.cfg.sample_interval;
    let mut extinct = false;
    loop {
        world.step();
        let pop = world.orgs.len();
        let gen = world.mean_generation();
        let done = pop == 0 || gen >= world.cfg.target_generations || world.step >= world.cfg.max_steps;
        if world.step % interval == 0 || done {
            rec.sample(&world)?;
        }
        if let Some(w) = snaps.as_mut() {
            if w.due(world.step) || done {
                w.write(&world)?;
            }
        }
        if verbose && world.step % 1000 == 0 {
            eprintln!("step {:>7}  gen {:>8.1}  pop {:>6}  {:>6.1}s",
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
    };
    if verbose {
        eprintln!("finished: {:?} in {:.1}s -> {}", summary, start.elapsed().as_secs_f64(), out.display());
    }
    Ok(summary)
}

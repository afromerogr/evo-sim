use evo_sim::config::Config;
use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str = "usage: evo-sim [--seed N] [--config FILE] [--out DIR] [--generations G] [--quiet]
  --seed N         RNG seed (default 1)
  --config FILE    parameter file (default config/default.toml if present, else built-in defaults)
  --out DIR        output directory (default output/seed<N>)
  --generations G  override target_generations
  --until COND     stop condition: 'generations' (default) or 'fixation' (stop when every organism
                   descends from one founder through its maternal line; caps still apply, and the
                   generation cap is raised to 100000 unless --generations is given)
  --snapshots N    write viewer snapshots every N steps to <out>/snapshots/
  --sparse         thin snapshots out over long runs (interval grows with the step count)
  --quiet          no progress output";

fn main() -> ExitCode {
    match real_main() {
        Ok(code) => code,
        Err(e) => {
            eprintln!("error: {e}\n\n{USAGE}");
            ExitCode::from(2)
        }
    }
}

fn real_main() -> Result<ExitCode, String> {
    let mut seed: u64 = 1;
    let mut config_path: Option<PathBuf> = None;
    let mut out: Option<PathBuf> = None;
    let mut generations: Option<f64> = None;
    let mut verbose = true;
    let mut snapshots: u64 = 0;
    let mut sparse = false;
    let mut until = evo_sim::Until::Generations;

    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut val = |name: &str| args.next().ok_or_else(|| format!("{name} needs a value"));
        match a.as_str() {
            "--seed" => seed = val("--seed")?.parse().map_err(|e| format!("--seed: {e}"))?,
            "--config" => config_path = Some(PathBuf::from(val("--config")?)),
            "--out" => out = Some(PathBuf::from(val("--out")?)),
            "--generations" => {
                generations = Some(val("--generations")?.parse().map_err(|e| format!("--generations: {e}"))?)
            }
            "--snapshots" => {
                snapshots = val("--snapshots")?.parse().map_err(|e| format!("--snapshots: {e}"))?;
                if snapshots == 0 {
                    return Err("--snapshots must be > 0".into());
                }
            }
            "--until" => {
                until = match val("--until")?.as_str() {
                    "generations" => evo_sim::Until::Generations,
                    "fixation" => evo_sim::Until::Fixation,
                    other => return Err(format!("--until: unknown condition '{other}'")),
                }
            }
            "--sparse" => sparse = true,
            "--quiet" => verbose = false,
            "-h" | "--help" => {
                println!("{USAGE}");
                return Ok(ExitCode::SUCCESS);
            }
            other => return Err(format!("unknown argument '{other}'")),
        }
    }

    let mut cfg = match config_path {
        Some(p) => Config::load(&p)?,
        None => {
            let default = PathBuf::from("config/default.toml");
            if default.exists() { Config::load(&default)? } else { Config::default() }
        }
    };
    if let Some(g) = generations {
        cfg.target_generations = g;
    } else if until == evo_sim::Until::Fixation {
        cfg.target_generations = 100_000.0;
        cfg.max_steps = cfg.max_steps.max(1_000_000);
    }
    let out = out.unwrap_or_else(|| PathBuf::from(format!("output/seed{seed}")));
    let opts = evo_sim::RunOptions { snapshot_every: snapshots, snapshot_sparse: sparse, until };
    let summary = evo_sim::run_with(cfg, seed, &out, verbose, &opts).map_err(|e| format!("I/O: {e}"))?;
    if verbose {
        eprintln!("stopped because: {}", summary.end.as_str());
    }
    if summary.extinct {
        eprintln!("population went extinct at step {}", summary.steps);
        return Ok(ExitCode::from(1));
    }
    Ok(ExitCode::SUCCESS)
}

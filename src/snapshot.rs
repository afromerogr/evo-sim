//! Compact JSON snapshots of the world for the 3D viewer (`viewer/index.html`).
//!
//! `snapshots/index.json` describes the run (grid, temperature per column, list of snapshot steps)
//! and is rewritten after every snapshot, so a viewer can open a run that is still in progress.
//! Each `snapshots/s<step>.json` holds column arrays (one entry per organism) plus the resource grid:
//! `{"step","generation","pop","id":[..],"x":[..],"y":[..],"opt":[..],"energy":[..],"glen":[..],
//!   "resource":[..]}` (resource is row-major, y * width + x).

use crate::grn::T_OPT;
use crate::world::World;
use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

pub struct SnapshotWriter {
    dir: PathBuf,
    every: u64,
    steps: Vec<u64>,
    seed: u64,
}

impl SnapshotWriter {
    pub fn new(out: &Path, every: u64, seed: u64) -> io::Result<Self> {
        let dir = out.join("snapshots");
        // Remove snapshots from an earlier run in the same directory so the index never mixes runs.
        if dir.exists() {
            fs::remove_dir_all(&dir)?;
        }
        fs::create_dir_all(&dir)?;
        Ok(SnapshotWriter { dir, every, steps: Vec::new(), seed })
    }

    pub fn due(&self, step: u64) -> bool {
        step % self.every == 0
    }

    pub fn write(&mut self, world: &World) -> io::Result<()> {
        let n = world.orgs.len();
        let mut s = String::with_capacity(64 + n * 28 + world.resource.len() * 5);
        write!(s, "{{\"step\":{},\"generation\":{:.2},\"pop\":{}", world.step, world.mean_generation(), n).unwrap();
        column(&mut s, "id", world.orgs.iter().map(|o| o.id.to_string()));
        column(&mut s, "x", world.orgs.iter().map(|o| o.x.to_string()));
        column(&mut s, "y", world.orgs.iter().map(|o| o.y.to_string()));
        column(&mut s, "opt", world.orgs.iter().map(|o| format!("{:.3}", o.traits[T_OPT])));
        column(&mut s, "energy", world.orgs.iter().map(|o| format!("{:.1}", o.energy)));
        column(&mut s, "glen", world.orgs.iter().map(|o| o.genome_len().to_string()));
        column(&mut s, "resource", world.resource.iter().map(|r| format!("{:.1}", r)));
        s.push('}');
        fs::write(self.dir.join(format!("s{:07}.json", world.step)), s)?;
        self.steps.push(world.step);
        self.write_index(world)
    }

    fn write_index(&self, world: &World) -> io::Result<()> {
        let cfg = &world.cfg;
        let mut s = String::new();
        write!(
            s,
            "{{\"version\":1,\"seed\":{},\"width\":{},\"height\":{},\"every\":{},\"resource_max\":{},\
             \"thermal_opt_min\":{},\"thermal_opt_max\":{},\"temp_min\":{},\"temp_max\":{}",
            self.seed,
            cfg.width,
            cfg.height,
            self.every,
            cfg.resource_max,
            cfg.thermal_opt_min,
            cfg.thermal_opt_max,
            cfg.temp_min,
            cfg.temp_max
        )
        .unwrap();
        column(&mut s, "temp", world.temp_col.iter().map(|t| format!("{:.4}", t)));
        column(&mut s, "steps", self.steps.iter().map(|t| t.to_string()));
        s.push('}');
        // Write-then-rename so a viewer polling the index never reads a half-written file.
        let tmp = self.dir.join("index.json.tmp");
        fs::write(&tmp, s)?;
        fs::rename(tmp, self.dir.join("index.json"))
    }
}

fn column<I: Iterator<Item = String>>(s: &mut String, name: &str, values: I) {
    write!(s, ",\"{}\":[", name).unwrap();
    for (i, v) in values.enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&v);
    }
    s.push(']');
}

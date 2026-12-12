//! Compact JSON snapshots of the world for the 3D viewer (`viewer/index.html`).
//!
//! `snapshots/index.json` describes the run (grid, temperature per column, list of snapshot steps)
//! and is rewritten after every snapshot, so a viewer can open a run that is still in progress.
//! Each `snapshots/s<step>.json` holds column arrays (one entry per organism) plus the resource grid:
//! `{"step","generation","pop","id":[..],"x":[..],"y":[..],"opt":[..],"energy":[..],"glen":[..],
//!   "lin":[..],"resource":[..]}` (resource is row-major, y * width + x; lin = maternal lineage).
//!
//! The index also carries whole-population statistics for every snapshot under `"stats"` (one array per
//! measure, aligned with `"steps"`), which the viewer uses to narrate the run and summarise it, plus
//! `"until"` (the stop condition) and, once the run has finished, `"end"` (why it stopped).

use crate::grn::{T_BREADTH, T_DISPERSAL, T_OPT};
use crate::world::World;
use std::fmt::Write as _;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

/// Whole-population measures per snapshot (see `measure`).
#[derive(Default)]
struct Stats {
    generation: Vec<f64>,
    pop: Vec<usize>,
    occupied: Vec<f64>,
    corr: Vec<f64>,
    mismatch: Vec<f64>,
    lineages: Vec<usize>,
    top_lineage: Vec<u64>,
    top_share: Vec<f64>,
    genome: Vec<f64>,
    dispersal: Vec<f64>,
    breadth: Vec<f64>,
    no_opt_gene: Vec<f64>,
}

pub struct SnapshotWriter {
    dir: PathBuf,
    every: u64,
    sparse: bool,
    last: u64,
    steps: Vec<u64>,
    seed: u64,
    until: &'static str,
    stats: Stats,
}

impl SnapshotWriter {
    pub fn new(out: &Path, every: u64, sparse: bool, seed: u64, until: &'static str) -> io::Result<Self> {
        let dir = out.join("snapshots");
        // Remove snapshots from an earlier run in the same directory so the index never mixes runs.
        if dir.exists() {
            fs::remove_dir_all(&dir)?;
        }
        fs::create_dir_all(&dir)?;
        Ok(SnapshotWriter { dir, every, sparse, last: 0, steps: Vec::new(), seed, until, stats: Stats::default() })
    }

    pub fn due(&self, step: u64) -> bool {
        if self.sparse {
            // Interval grows linearly with time: `every` early on, every/1000 of the step count later.
            step - self.last >= self.every.max(step * self.every / 1000)
        } else {
            step % self.every == 0
        }
    }

    /// Last snapshot of a run, recording why it stopped.
    pub fn write_final(&mut self, world: &World, end: &str) -> io::Result<()> {
        if self.steps.last() != Some(&world.step) {
            self.write_snapshot(world)?;
        }
        self.write_index(world, Some(end))
    }

    pub fn write(&mut self, world: &World) -> io::Result<()> {
        self.write_snapshot(world)?;
        self.write_index(world, None)
    }

    fn write_snapshot(&mut self, world: &World) -> io::Result<()> {
        let n = world.orgs.len();
        let mut s = String::with_capacity(64 + n * 28 + world.resource.len() * 5);
        write!(s, "{{\"step\":{},\"generation\":{:.2},\"pop\":{}", world.step, world.mean_generation(), n).unwrap();
        column(&mut s, "id", world.orgs.iter().map(|o| o.id.to_string()));
        column(&mut s, "x", world.orgs.iter().map(|o| o.x.to_string()));
        column(&mut s, "y", world.orgs.iter().map(|o| o.y.to_string()));
        column(&mut s, "opt", world.orgs.iter().map(|o| format!("{:.3}", o.traits[T_OPT])));
        column(&mut s, "energy", world.orgs.iter().map(|o| format!("{:.1}", o.energy)));
        column(&mut s, "glen", world.orgs.iter().map(|o| o.genome_len().to_string()));
        column(&mut s, "lin", world.orgs.iter().map(|o| o.lineage.to_string()));
        column(&mut s, "resource", world.resource.iter().map(|r| format!("{:.1}", r)));
        s.push('}');
        fs::write(self.dir.join(format!("s{:07}.json", world.step)), s)?;
        self.steps.push(world.step);
        self.last = world.step;
        self.measure(world);
        Ok(())
    }

    fn measure(&mut self, world: &World) {
        let n = world.orgs.len();
        let st = &mut self.stats;
        st.generation.push(world.mean_generation());
        st.pop.push(n);
        let (lineages, top, top_n) = world.lineage_counts();
        st.lineages.push(lineages);
        st.top_lineage.push(top);
        st.top_share.push(if n > 0 { top_n as f64 / n as f64 } else { 0.0 });
        let mut cols = vec![false; world.cfg.width];
        let (mut so, mut st_, mut soo, mut stt, mut sot, mut mis) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let (mut glen, mut disp, mut breadth, mut zero) = (0.0, 0.0, 0.0, 0usize);
        for o in &world.orgs {
            cols[o.x] = true;
            let (op, t) = (o.traits[T_OPT], world.temp_col[o.x]);
            so += op;
            st_ += t;
            soo += op * op;
            stt += t * t;
            sot += op * t;
            mis += (op - t).abs();
            glen += o.genome_len() as f64;
            disp += o.traits[T_DISPERSAL];
            breadth += o.traits[T_BREADTH];
            // No gene product binds the thermal receptor: the trait sits exactly at the middle of its range.
            if op == 0.5 * (world.cfg.thermal_opt_min + world.cfg.thermal_opt_max) {
                zero += 1;
            }
        }
        let nf = n.max(1) as f64;
        let cov = sot / nf - (so / nf) * (st_ / nf);
        let var = (soo / nf - (so / nf).powi(2)) * (stt / nf - (st_ / nf).powi(2));
        st.corr.push(if var > 1e-12 { cov / var.sqrt() } else { 0.0 });
        st.mismatch.push(mis / nf);
        st.occupied.push(cols.iter().filter(|&&c| c).count() as f64 / world.cfg.width as f64);
        st.genome.push(glen / nf);
        st.dispersal.push(disp / nf);
        st.breadth.push(breadth / nf);
        st.no_opt_gene.push(zero as f64 / nf);
    }

    fn write_index(&self, world: &World, end: Option<&str>) -> io::Result<()> {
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
        write!(s, ",\"until\":\"{}\",\"sparse\":{},\"n_founders\":{}", self.until, self.sparse, world.cfg.n_founders).unwrap();
        if let Some(e) = end {
            write!(s, ",\"end\":\"{e}\"").unwrap();
        }
        let st = &self.stats;
        let f3 = |v: &f64| format!("{v:.3}");
        s.push_str(",\"stats\":{\"_\":0");
        column(&mut s, "generation", st.generation.iter().map(|v| format!("{v:.2}")));
        column(&mut s, "pop", st.pop.iter().map(|v| v.to_string()));
        column(&mut s, "occupied", st.occupied.iter().map(f3));
        column(&mut s, "corr", st.corr.iter().map(f3));
        column(&mut s, "mismatch", st.mismatch.iter().map(f3));
        column(&mut s, "lineages", st.lineages.iter().map(|v| v.to_string()));
        column(&mut s, "top_lineage", st.top_lineage.iter().map(|v| v.to_string()));
        column(&mut s, "top_share", st.top_share.iter().map(f3));
        column(&mut s, "genome", st.genome.iter().map(|v| format!("{v:.1}")));
        column(&mut s, "dispersal", st.dispersal.iter().map(|v| format!("{v:.4}")));
        column(&mut s, "breadth", st.breadth.iter().map(f3));
        column(&mut s, "no_opt_gene", st.no_opt_gene.iter().map(f3));
        s.push_str("}}");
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

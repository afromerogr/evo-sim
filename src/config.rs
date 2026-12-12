//! Run configuration: built-in defaults overridden by a TOML-subset file.
//!
//! Supported syntax: `key = value` lines, `# comments`, and `[section]` headers (ignored; keys are flat).
//! Every field is declared once in the `config!` macro, which generates the struct, the defaults,
//! the parser and the serializer (written to `config_used.toml` for each run).

use std::path::Path;

macro_rules! config {
    ($( $(#[doc = $doc:expr])+ $name:ident : $ty:ty = $default:expr; )*) => {
        #[derive(Clone, Debug, PartialEq)]
        pub struct Config {
            $( $(#[doc = $doc])+ pub $name: $ty, )*
        }

        impl Default for Config {
            fn default() -> Self {
                Config { $( $name: $default, )* }
            }
        }

        impl Config {
            /// Set one field from its textual value.
            pub fn set(&mut self, key: &str, val: &str) -> Result<(), String> {
                match key {
                    $( stringify!($name) => {
                        self.$name = val
                            .parse::<$ty>()
                            .map_err(|e| format!("config key '{}': cannot parse '{}': {}", key, val, e))?;
                        Ok(())
                    } )*
                    _ => Err(format!("unknown config key '{}'", key)),
                }
            }

            /// Serialize every field (with its doc comment) as TOML.
            pub fn to_toml(&self) -> String {
                let mut s = String::new();
                $(
                    $( s.push_str(&format!("#{}\n", $doc)); )+
                    s.push_str(&format!("{} = {}\n", stringify!($name), self.$name));
                )*
                s
            }
        }
    };
}

config! {
    // ---------------- world ----------------
    /// Grid width; x is the temperature axis (hard edges).
    width: usize = 80;
    /// Grid height; y wraps around (torus).
    height: usize = 30;
    /// Temperature at x = 0.
    temp_min: f64 = -1.0;
    /// Temperature at x = width-1.
    temp_max: f64 = 1.0;
    /// Resource carrying capacity per cell.
    resource_max: f64 = 40.0;
    /// Logistic regrowth: R += regrowth * (resource_max - R) each step.
    resource_regrowth: f64 = 0.1;

    // ---------------- founders ----------------
    /// Number of founding organisms (mutated copies of one ancestor, placed uniformly at random).
    n_founders: usize = 3000;
    /// Fraction of the gradient (centred) where founders are placed; 1.0 = whole grid.
    founder_spread: f64 = 0.2;
    /// Energy each founder starts with.
    founder_energy: f64 = 10.0;
    /// Length (bases) of the ancestral haplotype.
    ancestor_length: usize = 400;
    /// Number of genes planted in the ancestral haplotype.
    ancestor_genes: usize = 8;

    // ---------------- energetics ----------------
    /// Maximum resource taken per step at efficiency 1.
    max_intake: f64 = 4.0;
    /// Fixed energy cost per step.
    basal_metabolism: f64 = 0.6;
    /// Energy cost per base of (diploid) genome per step.
    cost_per_base: f64 = 0.0003;
    /// Energy cost per unit of total gene expression per step.
    expression_cost: f64 = 0.02;
    /// Energy cost of moving one cell.
    move_cost: f64 = 0.2;

    // ---------------- life history ----------------
    /// Minimum age (steps) to reproduce.
    maturity_age: u32 = 3;
    /// Maximum lifespan in steps.
    max_age: u32 = 100;
    /// Per-step probability of death from extrinsic causes.
    extrinsic_mortality: f64 = 0.01;
    /// Fraction of the initiating parent's energy invested in an offspring.
    offspring_energy_frac: f64 = 0.5;
    /// Fraction of invested energy that reaches the offspring (the rest is lost).
    birth_efficiency: f64 = 0.8;

    // ---------------- trait ranges ----------------
    /// Thermal optimum range (min).
    thermal_opt_min: f64 = -1.5;
    /// Thermal optimum range (max).
    thermal_opt_max: f64 = 1.5;
    /// Thermal breadth (sigma) range (min).
    breadth_min: f64 = 0.1;
    /// Thermal breadth (sigma) range (max).
    breadth_max: f64 = 1.0;
    /// Specialist-generalist trade-off: peak efficiency = (breadth_min / sigma)^breadth_tradeoff.
    breadth_tradeoff: f64 = 0.5;
    /// Reproduction energy threshold range (min).
    repro_threshold_min: f64 = 4.0;
    /// Reproduction energy threshold range (max).
    repro_threshold_max: f64 = 40.0;
    /// Maximum per-step movement probability.
    dispersal_max: f64 = 0.5;

    // ---------------- gene regulatory network ----------------
    /// Matches (out of 8) that must be exceeded before a product binds a site or receptor.
    binding_threshold: usize = 3;
    /// Synchronous GRN update iterations during development.
    development_steps: usize = 10;
    /// Multiplier on summed receptor input before the trait sigmoid.
    trait_scale: f64 = 1.0;
    /// Strength of external input signals on genes whose cis-site binds them.
    input_gain: f64 = 4.0;
    /// If true, local temperature at birth is a GRN input (allows plasticity).
    sense_temperature: bool = false;

    // ---------------- mutation & recombination (per gamete) ----------------
    /// Point mutation probability per base.
    point_mutation_rate: f64 = 0.0005;
    /// Probability of one small insertion or deletion (1-10 bases).
    indel_rate: f64 = 0.05;
    /// Probability of one segmental duplication (20-200 bases).
    duplication_rate: f64 = 0.01;
    /// Probability of one segmental deletion (20-200 bases).
    deletion_rate: f64 = 0.01;
    /// Mean number of crossovers per meiosis (Poisson).
    crossover_rate: f64 = 1.0;
    /// Half-width (bases) of the window searched for a homologous 8-mer at crossover.
    homology_window: usize = 50;
    /// Haplotype length lower bound (deletions refused below it).
    min_genome_length: usize = 100;
    /// Haplotype length upper bound (insertions/duplications refused above it).
    max_genome_length: usize = 3000;

    // ---------------- run control & output ----------------
    /// Stop when the mean generation of living organisms reaches this.
    target_generations: f64 = 5000.0;
    /// Hard limit on simulation steps.
    max_steps: u64 = 300000;
    /// Steps between CSV samples.
    sample_interval: u64 = 50;
    /// Number of equal-width bands along the gradient used for regional statistics.
    n_regions: usize = 5;
    /// Number of most common alleles (global) reported per sample.
    top_alleles: usize = 20;
}

impl Config {
    pub fn parse_str(text: &str) -> Result<Config, String> {
        let mut cfg = Config::default();
        for (lineno, raw) in text.lines().enumerate() {
            let line = raw.split('#').next().unwrap_or("").trim();
            if line.is_empty() || line.starts_with('[') {
                continue;
            }
            let (k, v) = line
                .split_once('=')
                .ok_or_else(|| format!("line {}: expected 'key = value'", lineno + 1))?;
            let v = v.trim().trim_matches('"');
            cfg.set(k.trim(), v).map_err(|e| format!("line {}: {}", lineno + 1, e))?;
        }
        cfg.validate()?;
        Ok(cfg)
    }

    pub fn load(path: &Path) -> Result<Config, String> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("cannot read config {}: {}", path.display(), e))?;
        Config::parse_str(&text)
    }

    pub fn validate(&self) -> Result<(), String> {
        let mut errs = Vec::new();
        if self.width < 3 || self.height < 3 {
            errs.push("width and height must be >= 3".to_string());
        }
        if self.n_regions == 0 || self.n_regions > self.width {
            errs.push("n_regions must be in 1..=width".to_string());
        }
        if self.binding_threshold >= 8 {
            errs.push("binding_threshold must be < 8".to_string());
        }
        if self.sample_interval == 0 {
            errs.push("sample_interval must be > 0".to_string());
        }
        if self.ancestor_genes * 27 > self.ancestor_length {
            errs.push("ancestor_length too short for ancestor_genes".to_string());
        }
        if !(self.founder_spread > 0.0 && self.founder_spread <= 1.0) {
            errs.push("founder_spread must be in (0, 1]".to_string());
        }
        if self.breadth_min <= 0.0 || self.breadth_max < self.breadth_min {
            errs.push("need 0 < breadth_min <= breadth_max".to_string());
        }
        if errs.is_empty() {
            Ok(())
        } else {
            Err(errs.join("; "))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let mut c = Config::default();
        c.width = 17;
        c.sense_temperature = true;
        c.point_mutation_rate = 1.5e-4;
        let back = Config::parse_str(&c.to_toml()).unwrap();
        assert_eq!(c, back);
    }

    #[test]
    fn parses_sections_and_comments() {
        let c = Config::parse_str("[world]\nwidth = 50 # wide\n\n# c\nsense_temperature = true\n").unwrap();
        assert_eq!(c.width, 50);
        assert!(c.sense_temperature);
    }

    #[test]
    fn rejects_unknown_key() {
        assert!(Config::parse_str("nonsense = 3").is_err());
    }
}

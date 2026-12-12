use evo_sim::config::Config;
use std::path::PathBuf;

fn small() -> Config {
    Config {
        width: 24,
        height: 10,
        n_founders: 300,
        target_generations: 30.0,
        sample_interval: 10,
        ..Config::default()
    }
}

fn run(seed: u64, tag: &str) -> (String, String) {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("det-{tag}"));
    let s = evo_sim::run(small(), seed, &dir, false).unwrap();
    assert!(!s.extinct, "small test run went extinct");
    (
        std::fs::read_to_string(dir.join("timeseries.csv")).unwrap(),
        std::fs::read_to_string(dir.join("alleles.csv")).unwrap(),
    )
}

#[test]
fn same_seed_identical_output_different_seed_differs() {
    let a = run(1, "a");
    let b = run(1, "b");
    let c = run(2, "c");
    assert_eq!(a, b, "same seed must give bit-identical output");
    assert_ne!(a.0, c.0, "different seeds should give different output");
}

#[test]
fn default_toml_matches_builtin_defaults() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/config/default.toml");
    let cfg = Config::load(std::path::Path::new(path)).unwrap();
    assert_eq!(cfg, Config::default(), "config/default.toml drifted from Config::default()");
}

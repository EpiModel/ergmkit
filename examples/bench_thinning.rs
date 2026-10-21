//! Time of an exact one-off draw: by Poisson thinning (EpiModelHIV-p PR
//! #417's method), against the draw by node types, uncached and cached.
//!
//! `cargo run --release --example bench_thinning <scenario> [draws]`
//!
//! `<scenario>`: a one-off scenario written by epimodel-libergm's
//! `R/experiments/dump-scenarios.R` (`data/scenarios/ooff-<n>.txt`). Also a model with `absdiff` on a
//! continuous age (the draw by types cannot group it) on the same population.

use ergmkit::term::{AbsDiff, Edges, NodeFactor};
use ergmkit::{
    Attributes, Coefs, Dyad, DynNet, Model, Network, Rng, draw_dyadindep, draw_dyadindep_thinned, emhiv,
};
use std::time::Instant;

const ATTRS: [(&str, u32); 5] =
    [("age.grp", 5), ("race", 3), ("risk.grp", 5), ("deg.tot", 4), ("role.class", 3)];

fn read_scenario(path: &str) -> (u32, Vec<f64>, Vec<Vec<u32>>) {
    let text = std::fs::read_to_string(path).expect("scenario file");
    let mut tok = text.split_whitespace();
    let mut next = || tok.next().expect("scenario: missing token");
    for key in ["form_model", "", "pers_model", "", "n_nodes"] {
        let t = next();
        assert!(key.is_empty() || t == key, "scenario format");
    }
    let n: u32 = next().parse().unwrap();
    assert_eq!(next(), "control");
    for _ in 0..5 {
        next();
    }
    assert_eq!(next(), "form_coefs");
    let k: usize = next().parse().unwrap();
    let coefs = (0..k)
        .map(|_| next().parse::<f64>().unwrap())
        .map(|c| if c < -1e10 { f64::NEG_INFINITY } else { c })
        .collect();
    assert_eq!(next(), "pers_coefs");
    let k: usize = next().parse().unwrap();
    for _ in 0..k {
        next();
    }
    assert_eq!(next(), "form_attrs");
    let k: usize = next().parse().unwrap();
    let codes = (0..k).map(|_| (0..n).map(|_| next().parse().unwrap()).collect()).collect();
    (n, coefs, codes)
}

fn time_ms(draws: u32, mut f: impl FnMut() -> usize) -> (f64, f64) {
    let mut edges = 0.0;
    let t0 = Instant::now();
    for _ in 0..draws {
        edges += f() as f64;
    }
    (t0.elapsed().as_secs_f64() * 1e3 / f64::from(draws), edges / f64::from(draws))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (n, values, codes) = read_scenario(args.get(1).expect("scenario path"));
    let draws: u32 = args.get(2).map_or(50, |a| a.parse().expect("draws"));
    let mut attrs = Attributes::new(n as usize);
    for (&(name, levels), c) in ATTRS.iter().zip(&codes) {
        attrs.insert(name, levels, c.clone()).unwrap();
    }
    let model = emhiv::one_off_formation(&attrs).unwrap();
    let coefs = Coefs::new(&model, &values).unwrap();
    let mut rng = Rng::seed_from(1);
    let mut nw = Network::new(n);
    println!("{n} nodes, {draws} draws each; ms per draw, mean edges");

    let (ms, e) = time_ms(draws, || {
        draw_dyadindep(&mut nw, &model, &coefs, &attrs, &mut rng).unwrap();
        nw.n_edges()
    });
    println!("  EpiModelHIV-p one-off, by types, uncached:   {ms:7.2} ms  {e:8.1} edges");
    let mut dn = DynNet::new(n, std::iter::empty::<Dyad>());
    let (ms, e) = time_ms(draws, || {
        dn.draw_dyadindep(&model, &coefs, &attrs, &mut rng).unwrap();
        dn.network().n_edges()
    });
    println!("  EpiModelHIV-p one-off, by types, cached:     {ms:7.2} ms  {e:8.1} edges");
    let mut candidates = 0;
    let (ms, e) = time_ms(draws, || {
        candidates += draw_dyadindep_thinned(&mut nw, &model, &coefs, &attrs, &mut rng).unwrap();
        nw.n_edges()
    });
    println!(
        "  EpiModelHIV-p one-off, by thinning:          {ms:7.2} ms  {e:8.1} edges ({:.1} candidates per edge)",
        candidates as f64 / f64::from(draws) / e
    );

    // absdiff on a continuous age, a nodefactor at -Inf: the draw by types
    // cannot group this one
    let age: Vec<f64> = (0..n).map(|_| 15.0 + 50.0 * rng.unif()).collect();
    let active: Vec<u32> = (0..n).map(|_| u32::from(rng.unif() < 0.9)).collect();
    let mut attrs2 = Attributes::new(n as usize);
    let x = attrs2.insert_numeric("age", age).unwrap();
    let a = attrs2.insert("active.s", 2, active).unwrap();
    let model2 = Model::new().with(Edges).with(AbsDiff::new(x, 1.0)).with(NodeFactor::new(a));
    // the mean degree of the one-off network above, about 0.08
    let base = -(f64::from(n).ln()) - 3.0;
    let coefs2 = Coefs::new(&model2, &[base, -0.12, f64::NEG_INFINITY, 0.0]).unwrap();
    let mut candidates = 0;
    let (ms, e) = time_ms(draws, || {
        candidates += draw_dyadindep_thinned(&mut nw, &model2, &coefs2, &attrs2, &mut rng).unwrap();
        nw.n_edges()
    });
    println!(
        "  edges + absdiff(age) + nodefactor, thinning: {ms:7.2} ms  {e:8.1} edges ({:.1} candidates per edge)",
        candidates as f64 / f64::from(draws) / e
    );
}

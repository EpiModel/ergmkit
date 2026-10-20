//! Experiment: how many proposals a one-off (duration-1) step needs to be a
//! fresh draw of the formation ERGM, by proposal, starting point and schedule.
//!
//! `cargo run --release --example oneoff_mixing <scenario> [reps] [concurrent]`
//!
//! Environment: `METHODS` (comma-separated, all by default), `BUDGETS`
//! (comma-separated k), `SEED` (added to each cell's seed), `PER_REP` (print
//! the edges of every replicate).
//!
//! `<scenario>`: a one-off scenario of `R/experiments/dump-scenarios.R`
//! (`data/scenarios/ooff-<n>.txt`: EpiModelHIV-p's one-off model, its fitted
//! coefficients, the population's attributes and the fit's network).
//! `concurrent`: if given, the model gets a dyad-dependent `concurrent` term
//! with that coefficient.
//!
//! Each method runs `reps` steps of a fixed number of proposals k, each from
//! the fit's network (the previous week's) or from the empty network:
//! - `tnt`, `tnt_empty`: TNT, as tergm's one-off step;
//! - `weighted`, `weighted_empty`: [`WeightedTnt`], non-edges drawn by the
//!   propensity of the model's dyad-independent terms;
//! - `anneal_edges`: from empty, k / 2 proposals with the edges coefficient
//!   raised by ln 4 (edges built fast), then k / 2 at the model;
//! - `anneal_temp`: from the previous network, k / 2 proposals at temperature
//!   3 (every coefficient divided by 3), then k / 2 at the model;
//! - `indep_weighted`: from an exact draw of the model's dyad-independent
//!   terms (with a dyad-dependent term only), then [`WeightedTnt`];
//! - `tnt_rule`, `weighted_rule`: from the previous network, with tergm's
//!   stopping rule at EpiModelHIV-p's controls instead of a fixed k (k shown
//!   as 0; the mean number of proposals is printed).
//!
//! Compared with the reference, exact draws for the dyad-independent model, a
//! long weighted chain otherwise (`reference`): the share of the previous
//! network's edges kept, the edges, and the largest |z| over the model's
//! statistics (Welch, means over the replicates).

#![allow(clippy::many_single_char_names, clippy::needless_range_loop)] // an experiment script

use libergm::term::DegRange;
use libergm::{
    Attributes, Coefs, DiscordTnt, Dyad, DynNet, FixedSteps, Model, Network, Proposal, Rng, StergmModel,
    TergmControl, TergmStop, WeightedTnt, emhiv,
};
use std::time::Instant;

const ATTRS: [(&str, u32); 5] =
    [("age.grp", 5), ("race", 3), ("risk.grp", 5), ("deg.tot", 4), ("role.class", 3)];

struct Scenario {
    n: u32,
    coefs: Vec<f64>,
    codes: Vec<Vec<u32>>,
    edges: Vec<Dyad>,
}

fn read_scenario(path: &str) -> Scenario {
    let text = std::fs::read_to_string(path).expect("scenario file");
    let mut tok = text.split_whitespace();
    let mut next = || tok.next().expect("scenario: missing token");
    assert_eq!(next(), "form_model");
    next();
    assert_eq!(next(), "pers_model");
    next();
    assert_eq!(next(), "n_nodes");
    let n: u32 = next().parse().unwrap();
    assert_eq!(next(), "control");
    for _ in 0..5 {
        next();
    }
    assert_eq!(next(), "form_coefs");
    let k: usize = next().parse().unwrap();
    // the C engine's text format writes -Inf as a large negative number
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
    assert_eq!(next(), "pers_attrs");
    assert_eq!(next(), "0");
    assert_eq!(next(), "edges");
    let m: usize = next().parse().unwrap();
    let edges = (0..m)
        .map(|_| {
            let (i, j): (u32, u32) = (next().parse().unwrap(), next().parse().unwrap());
            Dyad::new(i, j)
        })
        .collect();
    Scenario { n, coefs, codes, edges }
}

/// The model's statistics of `nw`, adding its edges one at a time to an
/// empty network (the sum of the change statistics)
fn stats(model: &Model, attrs: &Attributes, nw: &Network) -> Vec<f64> {
    let mut built = Network::new(nw.n_nodes());
    built.track_degrees();
    let mut out = vec![0.0; model.len()];
    for &d in nw.edges() {
        let ctx = libergm::term::Context { degrees: built.degrees().unwrap(), attrs };
        model.add_change(&ctx, d, false, &mut out);
        built.insert(d);
    }
    out
}

fn key(d: Dyad) -> u64 {
    let (i, j) = d.nodes();
    u64::from(i) << 32 | u64::from(j)
}

struct Outcome {
    kept: f64,
    edges: f64,
    stats: Vec<f64>,
    ms: f64,
}

fn mean_sd(x: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    let v = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n - 1.0);
    (m, v.sqrt())
}

#[allow(clippy::too_many_lines)] // a script
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let scenario = read_scenario(args.get(1).expect("scenario path"));
    let reps: usize = args.get(2).map_or(20, |a| a.parse().expect("reps"));
    let concurrent: Option<f64> = args.get(3).map(|a| a.parse().expect("concurrent coefficient"));
    let n = scenario.n;

    let mut attrs = Attributes::new(n as usize);
    for (&(name, levels), codes) in ATTRS.iter().zip(&scenario.codes) {
        attrs.insert(name, levels, codes.clone()).unwrap();
    }
    let mut formation = emhiv::one_off_formation(&attrs).unwrap();
    let mut values = scenario.coefs.clone();
    if let Some(c) = concurrent {
        formation = formation.with(DegRange::concurrent());
        values.push(c);
    }
    let labels = formation.labels(&attrs);
    let independent = formation.is_dyad_independent();
    let model = StergmModel { formation, persistence: None };
    let coefs = model.coefs(&values, None).unwrap();
    let form_coefs = Coefs::new(&model.formation, &values).unwrap();
    let weights = WeightedTnt::new(&model.formation, &form_coefs, &attrs, 0.01).unwrap();
    let previous: Vec<Dyad> = scenario.edges.clone();
    let previous_keys: std::collections::HashSet<u64> = previous.iter().map(|&d| key(d)).collect();
    let kept_exact = previous.iter().map(|&d| weights.dyad_prob(d)).sum::<f64>() / previous.len() as f64;
    println!(
        "{n} nodes, {} node types, {} previous edges; model {}{}; {reps} replicates per cell",
        weights.n_types(),
        previous.len(),
        if independent { "dyad-independent" } else { "with concurrent " },
        concurrent.map_or(String::new(), |c| format!("{c}")),
    );
    if independent {
        println!(
            "exact: {:.1} expected edges, {:.4}% of the previous edges kept",
            weights.expected_edges(),
            100.0 * kept_exact
        );
    }

    let outcome = |nw: &Network, ms: f64| Outcome {
        kept: nw.edges().iter().filter(|&&d| previous_keys.contains(&key(d))).count() as f64
            / previous.len() as f64,
        edges: nw.n_edges() as f64,
        stats: stats(&model.formation, &attrs, nw),
        ms,
    };

    // the reference
    let mut rng = Rng::seed_from(99);
    let reference: Vec<Outcome> = (0..reps.max(100))
        .map(|_| {
            let t0 = Instant::now();
            let mut dn = DynNet::new(n, previous.iter().copied());
            if independent {
                dn.draw_dyadindep(&model.formation, &form_coefs, &attrs, &mut rng).unwrap();
            } else {
                let k = (200.0 * weights.expected_edges()) as u32;
                dn.step(&model, &coefs, &attrs, &weights, &mut FixedSteps(k), &mut rng);
            }
            outcome(dn.network(), t0.elapsed().as_secs_f64() * 1e3)
        })
        .collect();
    let ref_name = if independent { "exact draw" } else { "reference (weighted, 200E)" };
    if std::env::var("PER_REP").is_ok() {
        let edges: Vec<String> = reference.iter().map(|o| format!("{}", o.edges)).collect();
        println!("  reference edges per replicate: {}", edges.join(" "));
    }

    let summarize = |name: &str, k: u64, out: &[Outcome]| {
        let kept: Vec<f64> = out.iter().map(|o| o.kept).collect();
        let edges: Vec<f64> = out.iter().map(|o| o.edges).collect();
        let (re, _) = mean_sd(&reference.iter().map(|o| o.edges).collect::<Vec<_>>());
        let mut worst = (0.0f64, String::new());
        for s in 0..labels.len() {
            let a: Vec<f64> = out.iter().map(|o| o.stats[s]).collect();
            let b: Vec<f64> = reference.iter().map(|o| o.stats[s]).collect();
            let ((ma, sa), (mb, sb)) = (mean_sd(&a), mean_sd(&b));
            let se = (sa * sa / a.len() as f64 + sb * sb / b.len() as f64).sqrt();
            if se > 0.0 && ((ma - mb) / se).abs() > worst.0.abs() {
                worst = ((ma - mb) / se, labels[s].clone());
            }
        }
        let ms = out.iter().map(|o| o.ms).sum::<f64>() / out.len() as f64;
        println!(
            "{name:<15} {k:>9} {:>9.3}% {:>8.3} {:>+7.1} {:<26} {:>9.1}",
            100.0 * mean_sd(&kept).0,
            mean_sd(&edges).0 / re,
            worst.0,
            worst.1,
            ms
        );
    };

    println!(
        "\nmethod                  k     kept    edges/ref  max z  worst statistic              ms/step"
    );
    summarize(ref_name, 0, &reference);
    let budgets: Vec<u64> = if let Ok(b) = std::env::var("BUDGETS") {
        b.split(',').map(|x| x.parse::<f64>().unwrap() as u64).collect()
    } else if n <= 10_000 {
        vec![1_000, 3_000, 10_000, 30_000, 100_000, 300_000, 1_000_000]
    } else {
        vec![10_000, 30_000, 100_000, 300_000, 1_000_000, 3_000_000]
    };
    let tnt = DiscordTnt::new(0.0).unwrap();
    let scaled = |f: &dyn Fn(usize, f64) -> f64| {
        let v: Vec<f64> = values.iter().enumerate().map(|(i, &c)| f(i, c)).collect();
        model.coefs(&v, None).unwrap()
    };
    let hot = scaled(&|_, c| c / 3.0);
    let boosted = scaled(&|i, c| if i == 0 { c + 4f64.ln() } else { c });
    // the dyad-independent part of the model, for the indep_weighted start
    let indep_model = emhiv::one_off_formation(&attrs).unwrap();
    let indep_coefs = Coefs::new(&indep_model, &scenario.coefs).unwrap();
    let mut methods = vec!["tnt", "weighted", "tnt_empty", "weighted_empty", "anneal_edges", "anneal_temp"];
    if !independent {
        methods.push("indep_weighted");
    }
    methods.extend(["tnt_rule", "weighted_rule"]);
    if let Ok(only) = std::env::var("METHODS") {
        methods.retain(|m| only.split(',').any(|o| o == *m));
    }
    for &method in &methods {
        let budgets: Vec<u64> = if method == "indep_weighted" {
            budgets.iter().copied().chain(std::iter::once(0)).collect()
        } else if method.ends_with("_rule") {
            vec![0]
        } else {
            budgets.clone()
        };
        let mut proposals = 0u64;
        for &k in &budgets {
            let seed = std::env::var("SEED").map_or(0, |s| s.parse::<u64>().unwrap());
            let mut rng = Rng::seed_from(k + seed);
            let out: Vec<Outcome> = (0..reps)
                .map(|_| {
                    let t0 = Instant::now();
                    let empty_start = matches!(method, "tnt_empty" | "weighted_empty" | "anneal_edges");
                    let mut dn = if empty_start {
                        DynNet::new(n, std::iter::empty())
                    } else {
                        DynNet::new(n, previous.iter().copied())
                    };
                    let k = k as u32;
                    let run = |dn: &mut DynNet,
                               c: &libergm::StergmCoefs,
                               p: &dyn ProposalRef,
                               k: u32,
                               rng: &mut Rng| {
                        p.step(dn, &model, c, &attrs, k, rng);
                    };
                    match method {
                        "tnt" | "tnt_empty" => run(&mut dn, &coefs, &tnt, k, &mut rng),
                        "weighted" | "weighted_empty" => {
                            // built at every step, as a module would
                            let w = WeightedTnt::new(&model.formation, &form_coefs, &attrs, 0.01).unwrap();
                            run(&mut dn, &coefs, &w, k, &mut rng);
                        }
                        "anneal_edges" => {
                            run(&mut dn, &boosted, &tnt, k / 2, &mut rng);
                            run(&mut dn, &coefs, &tnt, k - k / 2, &mut rng);
                        }
                        "anneal_temp" => {
                            run(&mut dn, &hot, &tnt, k / 2, &mut rng);
                            run(&mut dn, &coefs, &tnt, k - k / 2, &mut rng);
                        }
                        "tnt_rule" | "weighted_rule" => {
                            let mut stop = TergmStop::new(TergmControl::default()).unwrap();
                            proposals += u64::from(if method == "tnt_rule" {
                                dn.step(&model, &coefs, &attrs, &tnt, &mut stop, &mut rng)
                            } else {
                                let w =
                                    WeightedTnt::new(&model.formation, &form_coefs, &attrs, 0.01).unwrap();
                                dn.step(&model, &coefs, &attrs, &w, &mut stop, &mut rng)
                            });
                        }
                        "indep_weighted" => {
                            dn.draw_dyadindep(&indep_model, &indep_coefs, &attrs, &mut rng).unwrap();
                            if k > 0 {
                                let w =
                                    WeightedTnt::new(&model.formation, &form_coefs, &attrs, 0.01).unwrap();
                                run(&mut dn, &coefs, &w, k, &mut rng);
                            }
                        }
                        _ => unreachable!(),
                    }
                    outcome(dn.network(), t0.elapsed().as_secs_f64() * 1e3)
                })
                .collect();
            if std::env::var("PER_REP").is_ok() {
                let edges: Vec<String> = out.iter().map(|o| format!("{}", o.edges)).collect();
                println!("  {method} {k} edges per replicate: {}", edges.join(" "));
            }
            summarize(method, k, &out);
            if method.ends_with("_rule") {
                println!("  {method}: {:.0} proposals per step on average", proposals as f64 / reps as f64);
            }
        }
    }
}

/// One step of `k` proposals with a given proposal (object-safe wrapper).
trait ProposalRef {
    fn step(
        &self,
        dn: &mut DynNet,
        model: &StergmModel,
        coefs: &libergm::StergmCoefs,
        attrs: &Attributes,
        k: u32,
        rng: &mut Rng,
    );
}

impl<P: Proposal> ProposalRef for P {
    fn step(
        &self,
        dn: &mut DynNet,
        model: &StergmModel,
        coefs: &libergm::StergmCoefs,
        attrs: &Attributes,
        k: u32,
        rng: &mut Rng,
    ) {
        dn.step(model, coefs, attrs, self, &mut FixedSteps(k), rng);
    }
}

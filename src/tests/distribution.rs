//! The time step's exact distribution, on a network small enough to list
//! every state (4 nodes, 6 dyads, 64 networks).
//!
//! With a fixed number of proposals long enough to mix, a step from y0 is a
//! draw from P(y | y0), proportional to exp(theta . g(y | y0)) for Form +
//! Persist (formation on y | y0, persistence on y & y0), or exp(theta . g(y))
//! for the formation model alone. A chi-square test compares the step's
//! outcomes with it.

use super::weighted::WeightedTnt;
use super::{StepFresh, fixed, per_node};
use crate::compile::term::{DegRange, Edges, NodeFactor, NodeMatch};
use crate::engine::DiscordTnt;
use crate::network::Network;
use crate::{Attributes, Dyad, DynamicNetwork, Model, StergmModel};
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

const N: u32 = 4;
const DYADS: [(u32, u32); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const Y0: u32 = 0b00_1011; // dyads 0-1, 0-2, 1-2

fn edges_of(state: u32) -> impl Iterator<Item = Dyad> {
    (0..6)
        .filter(move |k| state >> k & 1 == 1)
        .map(|k| Dyad::from(DYADS[k]))
}

fn state_of(network: &Network) -> u32 {
    (0..6)
        .filter(|&k| network.contains(Dyad::from(DYADS[k])))
        .map(|k| 1 << k)
        .sum()
}

/// edges and concurrent (nodes of degree 2+)
fn stats_of(state: u32) -> (f64, f64) {
    let mut degree = [0u32; N as usize];
    let mut edges = 0.0;
    for d in edges_of(state) {
        edges += 1.0;
        degree[d.low() as usize] += 1;
        degree[d.high() as usize] += 1;
    }
    (edges, degree.iter().filter(|&&k| k >= 2).count() as f64)
}

/// 99.9% quantile of the chi-square distribution
fn critical_chi2(degrees_of_freedom: usize) -> f64 {
    match degrees_of_freedom {
        63 => 103.4,
        15 => 37.7,
        _ => unreachable!(),
    }
}

fn chi2(counts: &[u32], p: &[f64]) -> (f64, usize) {
    let n: u32 = counts.iter().sum();
    let total: f64 = p.iter().sum();
    let mut stat = 0.0;
    let mut cells = 0;
    for (&c, &w) in counts.iter().zip(p) {
        if w > 0.0 {
            let expected = f64::from(n) * w / total;
            stat += (f64::from(c) - expected).powi(2) / expected;
            cells += 1;
        } else {
            assert_eq!(c, 0, "a state of probability 0 was reached");
        }
    }
    (stat, cells - 1)
}

fn check_distribution(separable: bool, discordance_fraction: f64) {
    let (formation_coefs, persistence_coefs) = ([-0.4, -0.8], [1.1]);
    let attributes = Attributes::new(N as usize);
    let model = StergmModel {
        formation: Model::new().with(Edges).with(DegRange::concurrent()),
        persistence: separable.then(|| Model::new().with(Edges)),
    };
    let coefs = model
        .coefs(
            &formation_coefs,
            separable.then_some(&persistence_coefs[..]),
        )
        .unwrap();
    let p: Vec<f64> = (0..64)
        .map(|s| {
            let eta = if separable {
                let (eu, cu) = stats_of(s | Y0);
                let (ex, _) = stats_of(s & Y0);
                formation_coefs[0] * eu + formation_coefs[1] * cu + persistence_coefs[0] * ex
            } else {
                let (e, c) = stats_of(s);
                formation_coefs[0] * e + formation_coefs[1] * c
            };
            eta.exp()
        })
        .collect();

    let proposal = DiscordTnt::new(discordance_fraction).unwrap();
    let mut rng = Xoshiro256StarStar::seed_from_u64(42);
    let mut counts = [0u32; 64];
    for _ in 0..20_000 {
        let mut dynamic_network = DynamicNetwork::new(N, edges_of(Y0));
        let n_mh = dynamic_network.step(
            &model,
            &coefs,
            &attributes,
            &proposal,
            &mut fixed(200),
            &mut rng,
        );
        assert_eq!(n_mh, 200);
        counts[state_of(dynamic_network.network()) as usize] += 1;
    }
    let (stat, degrees_of_freedom) = chi2(&counts, &p);
    assert!(
        stat < critical_chi2(degrees_of_freedom),
        "separable {separable}, discordance_fraction {discordance_fraction}: \
         chi2 = {stat:.1} ({degrees_of_freedom} degrees of freedom)"
    );
}

#[test]
fn form_and_persist() {
    for discordance_fraction in [0.5, 0.2, 0.0] {
        check_distribution(true, discordance_fraction);
    }
}

#[test]
fn formation_only() {
    for discordance_fraction in [0.0, 0.5] {
        check_distribution(false, discordance_fraction);
    }
}

/// Formation edges + concurrent + nodematch(a) with a -Inf coefficient: the
/// two dyads within a class (0-1 and 2-3, not in y0) never form.
#[test]
fn structural_zero() {
    let mut attributes = Attributes::new(N as usize);
    let a = attributes
        .insert_categorical("a", 2, vec![0, 0, 1, 1])
        .unwrap();
    let model = StergmModel {
        formation: Model::new()
            .with(Edges)
            .with(DegRange::concurrent())
            .with(NodeMatch::new(a)),
        persistence: Some(Model::new().with(Edges)),
    };
    let (formation_coefs, persistence_coefs) = ([-0.4, -0.8, f64::NEG_INFINITY], [1.1]);
    let coefs = model
        .coefs(&formation_coefs, Some(&persistence_coefs))
        .unwrap();
    let y0 = 0b00_0010; // dyad 0-2
    let same_class = |s: u32| s & 0b10_0001 != 0; // dyads 0-1 or 2-3
    let p: Vec<f64> = (0..64)
        .map(|s| {
            if same_class(s) {
                return 0.0;
            }
            let (eu, cu) = stats_of(s | y0);
            let (ex, _) = stats_of(s & y0);
            (formation_coefs[0] * eu + formation_coefs[1] * cu + persistence_coefs[0] * ex).exp()
        })
        .collect();
    let proposal = DiscordTnt::new(0.5).unwrap();
    let mut rng = Xoshiro256StarStar::seed_from_u64(7);
    let mut counts = [0u32; 64];
    for _ in 0..20_000 {
        let mut dynamic_network = DynamicNetwork::new(N, edges_of(y0));
        dynamic_network.step(
            &model,
            &coefs,
            &attributes,
            &proposal,
            &mut fixed(200),
            &mut rng,
        );
        counts[state_of(dynamic_network.network()) as usize] += 1;
    }
    let (stat, degrees_of_freedom) = chi2(&counts, &p);
    assert!(
        stat < critical_chi2(degrees_of_freedom),
        "chi2 = {stat:.1} ({degrees_of_freedom} degrees of freedom)"
    );
}

/// The weighted TNT proposal (non-edges drawn by the propensity of the model's
/// dyad-independent terms) keeps the formation model's distribution, with a
/// dyad-dependent term (concurrent) and heterogeneous propensities
/// (nodefactor), from y0 and from the empty network.
#[test]
fn weighted_tnt_formation() {
    let mut attributes = Attributes::new(N as usize);
    let a = attributes
        .insert_categorical("a", 2, vec![0, 0, 0, 1])
        .unwrap();
    let model = StergmModel {
        formation: Model::new()
            .with(Edges)
            .with(DegRange::concurrent())
            .with(NodeFactor::new(a)),
        persistence: None,
    };
    let formation_values = [-0.6, -0.7, 0.0, 1.3];
    let coefs = model.coefs(&formation_values, None).unwrap();
    let codes = [0u32, 0, 0, 1];
    let p: Vec<f64> = (0..64)
        .map(|s| {
            let (e, c) = stats_of(s);
            let ends_1: f64 = edges_of(s)
                .map(|d| f64::from(codes[d.low() as usize] + codes[d.high() as usize]))
                .sum();
            (formation_values[0] * e + formation_values[1] * c + formation_values[3] * ends_1).exp()
        })
        .collect();
    let formation_coefs = crate::Coefs::new(&model.formation, &formation_values).unwrap();
    let proposal = WeightedTnt::new(&model.formation, &formation_coefs, &attributes, 0.2).unwrap();
    for start in [Y0, 0] {
        let mut rng = Xoshiro256StarStar::seed_from_u64(7);
        let mut counts = [0u32; 64];
        for _ in 0..20_000 {
            let mut dynamic_network = DynamicNetwork::new(N, edges_of(start));
            dynamic_network.step(
                &model,
                &coefs,
                &attributes,
                &proposal,
                &mut fixed(200),
                &mut rng,
            );
            counts[state_of(dynamic_network.network()) as usize] += 1;
        }
        let (stat, degrees_of_freedom) = chi2(&counts, &p);
        assert!(
            stat < critical_chi2(degrees_of_freedom),
            "weighted TNT from {start:#b}: \
             chi2 = {stat:.1} ({degrees_of_freedom} degrees of freedom)"
        );
    }
}

/// The separable step (`DynamicNetwork::step_separable`: persistence drawn
/// exactly, formation by MCMC over the non-edges of y0, or exactly by thinning
/// when it can be) has the step's distribution, the one tergm's chain reaches.
#[test]
fn separable_step() {
    for concurrent in [true, false] {
        let attributes = Attributes::new(N as usize);
        let mut formation = Model::new().with(Edges);
        if concurrent {
            formation = formation.with(DegRange::concurrent());
        }
        let model = StergmModel {
            formation,
            persistence: Some(Model::new().with(Edges)),
        };
        let formation_coefs = if concurrent {
            vec![-0.4, -0.8]
        } else {
            vec![-0.4]
        };
        let persistence_coefs = [1.1];
        let coefs = model
            .coefs(&formation_coefs, Some(&persistence_coefs))
            .unwrap();
        let p: Vec<f64> = (0..64)
            .map(|s| {
                let (eu, cu) = stats_of(s | Y0);
                let (ex, _) = stats_of(s & Y0);
                let c = if concurrent {
                    formation_coefs[1] * cu
                } else {
                    0.0
                };
                (formation_coefs[0] * eu + c + persistence_coefs[0] * ex).exp()
            })
            .collect();
        let mut rng = Xoshiro256StarStar::seed_from_u64(17);
        let mut counts = [0u32; 64];
        for _ in 0..20_000 {
            let mut dynamic_network = DynamicNetwork::new(N, edges_of(Y0));
            let n_mh = dynamic_network.step_separable_fresh(
                &model,
                &coefs,
                &attributes,
                &mut fixed(100),
                &mut rng,
            );
            assert_eq!(n_mh, if concurrent { 100 } else { 0 });
            counts[state_of(dynamic_network.network()) as usize] += 1;
        }
        let (stat, degrees_of_freedom) = chi2(&counts, &p);
        assert!(
            stat < critical_chi2(degrees_of_freedom),
            "concurrent {concurrent}: chi2 = {stat:.1} ({degrees_of_freedom} degrees of freedom)"
        );
    }
}

/// Proposals per node: as many proposals per step as asked per node.
#[test]
fn proposals_per_node() {
    let attributes = Attributes::new(40);
    let model = StergmModel {
        formation: Model::new().with(Edges),
        persistence: Some(Model::new().with(Edges)),
    };
    let coefs = model.coefs(&[-2.0], Some(&[1.0])).unwrap();
    let mut dynamic_network = DynamicNetwork::new(40, []);
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    let proposal = DiscordTnt::new(0.5).unwrap();
    let mut stop = per_node(2.5).unwrap();
    assert_eq!(
        dynamic_network.step(&model, &coefs, &attributes, &proposal, &mut stop, &mut rng),
        100
    );
    assert!(per_node(0.0).is_err() && per_node(f64::NAN).is_err());
}

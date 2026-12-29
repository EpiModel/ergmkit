//! The exact draw by Poisson thinning: every dyad is an edge with its
//! probability, numeric attributes included, and it draws the same networks
//! in distribution as the draw by node types.

#![allow(clippy::many_single_char_names)] // the attributes a, b, x of a toy model

use crate::compile::MAX_INPUT_MAGNITUDE;
use crate::compile::parts::EtaParts;
use crate::compile::term::{
    AbsDiff, DegRange, Edges, NodeCov, NodeFactor, NodeMatch, NodeMix, Term,
};
use crate::engine::dyadindep::{DrawCache, draw_dyadindep};
use crate::engine::thinning::{draw_dyadindep_thinned, rounding_slack};
use crate::network::Network;
use crate::{Attributes, Coefs, Dyad, Error, Model};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

/// The edge probability of every dyad under `model`
fn probabilities(
    model: &Model,
    coefs: &Coefs,
    attributes: &Attributes,
    n: u32,
) -> Vec<(Dyad, f64)> {
    let zero = vec![0; n as usize];
    let view = crate::compile::term::NetworkView {
        degrees: &zero,
        attributes,
    };
    let mut out = Vec::new();
    let mut changes = vec![0.0; model.len()];
    for i in 0..n {
        for j in i + 1..n {
            let d = Dyad::new(i, j);
            changes.fill(0.0);
            model.add_change(&view, d, false, &mut changes);
            let eta = crate::math::eta_from(0.0, &changes, coefs.values());
            out.push((
                d,
                if eta == f64::NEG_INFINITY {
                    0.0
                } else {
                    1.0 / (1.0 + (-eta).exp())
                },
            ));
        }
    }
    out
}

/// Every term the draw supports, with structural zeros, positive dyadic
/// coefficients (the bound matters) and a positive absdiff coefficient.
#[test]
fn every_dyad_has_its_probability() {
    let n = 7;
    let mut attributes = Attributes::new(n as usize);
    let a = attributes
        .insert_categorical("a", 3, vec![0, 1, 2, 0, 1, 2, 1])
        .unwrap();
    let b = attributes
        .insert_categorical("b", 2, vec![0, 0, 1, 1, 0, 1, 1])
        .unwrap();
    let x = attributes
        .insert_numeric("x", vec![18.0, 25.5, 33.0, 41.2, 52.0, 60.7, 29.9])
        .unwrap();
    let model = Model::new()
        .with(Edges)
        .with(NodeFactor::new(a))
        .with(NodeCov::new(x))
        .with(NodeMatch::diff(b))
        .with(NodeMix::new(a))
        .with(AbsDiff::new(x, 1.0))
        .with(NodeMatch::among(a, &[1]));
    // edges; nodefactor a (3); nodecov x; nodematch b diff (2); nodemix a (6);
    // absdiff x; nodematch a among level 1
    let values = [
        -0.5,
        0.0,
        0.4,
        -0.3,
        -0.01,
        0.8,
        -0.6,
        0.0,
        0.3,
        f64::NEG_INFINITY,
        -0.2,
        0.5,
        0.1,
        0.015,
        0.9,
    ];
    let coefs = Coefs::new(&model, &values).unwrap();
    let p = probabilities(&model, &coefs, &attributes, n);
    assert!(
        p.iter().any(|&(_, q)| q == 0.0),
        "the model should have structural zeros"
    );

    let draws = 40_000;
    let mut rng = Xoshiro256StarStar::seed_from_u64(11);
    let mut network = Network::new(n);
    let mut counts = vec![0u32; p.len()];
    for _ in 0..draws {
        draw_dyadindep_thinned(&mut network, &model, &coefs, &attributes, &mut rng).unwrap();
        for (k, &(d, _)) in p.iter().enumerate() {
            counts[k] += u32::from(network.contains(d));
        }
    }
    for (k, &(d, q)) in p.iter().enumerate() {
        let f = f64::from(counts[k]) / f64::from(draws);
        if q == 0.0 {
            assert_eq!(counts[k], 0, "dyad {d:?} is a structural zero");
            continue;
        }
        let z = (f - q) / (q * (1.0 - q) / f64::from(draws)).sqrt();
        assert!(
            z.abs() < 4.5,
            "dyad {d:?}: frequency {f:.4} against probability {q:.4} (z = {z:.1})"
        );
    }
}

/// Same distribution as the draw by types on a categorical model: the edge
/// count and the statistics, over many draws.
#[test]
fn same_as_the_draw_by_types() {
    let n = 400;
    let mut rng = Xoshiro256StarStar::seed_from_u64(3);
    let mut attributes = Attributes::new(n as usize);
    let age = attributes
        .insert_categorical("age", 5, (0..n).map(|_| rng.random_range(0..5)).collect())
        .unwrap();
    let race = attributes
        .insert_categorical("race", 3, (0..n).map(|_| rng.random_range(0..3)).collect())
        .unwrap();
    let role = attributes
        .insert_categorical("role", 3, (0..n).map(|_| rng.random_range(0..3)).collect())
        .unwrap();
    let model = Model::new()
        .with(Edges)
        .with(NodeMatch::new(age))
        .with(NodeFactor::new(age))
        .with(NodeMatch::new(race))
        .with(NodeMix::new(race))
        .with(NodeMatch::diff(role));
    let mut values = vec![-6.0, 0.8, 0.0, 0.5, 0.7, 0.9, 1.1, 0.6];
    values.extend([0.0, 0.3, -0.2, 0.1, 0.4, -0.1]); // nodemix race (6)
    values.extend([f64::NEG_INFINITY, f64::NEG_INFINITY, 0.0]); // nodematch role diff
    let coefs = Coefs::new(&model, &values).unwrap();
    let zero = vec![0; n as usize];
    let view = crate::compile::term::NetworkView {
        degrees: &zero,
        attributes: &attributes,
    };
    let stats = |network: &Network| {
        let mut s = vec![0.0; model.len()];
        for &d in network.edges() {
            model.add_change(&view, d, false, &mut s);
        }
        s
    };
    let draws = 3000;
    let mut network = Network::new(n);
    let mut by_types = Vec::new();
    let mut thinned = Vec::new();
    for _ in 0..draws {
        draw_dyadindep(
            &mut network,
            &model,
            &coefs,
            &attributes,
            &mut rng,
            &mut DrawCache::default(),
        )
        .unwrap();
        by_types.push(stats(&network));
        draw_dyadindep_thinned(&mut network, &model, &coefs, &attributes, &mut rng).unwrap();
        thinned.push(stats(&network));
    }
    let mean_var = |x: &[Vec<f64>], s: usize| {
        let m = x.iter().map(|v| v[s]).sum::<f64>() / x.len() as f64;
        let v = x.iter().map(|v| (v[s] - m).powi(2)).sum::<f64>() / (x.len() as f64 - 1.0);
        (m, v)
    };
    for s in 0..model.len() {
        let ((ma, va), (mb, vb)) = (mean_var(&by_types, s), mean_var(&thinned, s));
        if va + vb == 0.0 {
            assert!((ma - mb).abs() < 1e-12, "statistic {s}: {ma} against {mb}");
            continue;
        }
        let z = (ma - mb) / ((va + vb) / f64::from(draws)).sqrt();
        assert!(
            z.abs() < 4.5,
            "statistic {s}: types {ma:.2}, thinning {mb:.2} (z = {z:.1})"
        );
    }
}

#[test]
fn the_draw_by_types_refuses_numeric_terms() {
    let mut attributes = Attributes::new(4);
    let x = attributes
        .insert_numeric("x", vec![1.0, 2.0, 3.0, 4.0])
        .unwrap();
    let model = Model::new().with(Edges).with(AbsDiff::new(x, 1.0));
    let coefs = Coefs::new(&model, &[-1.0, -0.2]).unwrap();
    let mut network = Network::new(4);
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    assert_eq!(
        draw_dyadindep(
            &mut network,
            &model,
            &coefs,
            &attributes,
            &mut rng,
            &mut DrawCache::default(),
        ),
        Err(Error::NumericAttributes)
    );
    assert!(draw_dyadindep_thinned(&mut network, &model, &coefs, &attributes, &mut rng).is_ok());
}

/// Levels that make more than 2048 combinations are refused by the draw by
/// types, whichever codes the nodes have, and the network is left as it was;
/// 2048 combinations are drawn.
#[test]
fn the_draw_by_types_refuses_more_than_2048_codes() {
    let draw = |levels: [u32; 2]| {
        let mut attributes = Attributes::new(3);
        let mut model = Model::new().with(Edges);
        for (name, k) in ["a", "b"].into_iter().zip(levels) {
            let attribute = attributes
                .insert_categorical(name, k, vec![0, 1, 0])
                .unwrap();
            model = model.with(NodeMatch::new(attribute));
        }
        let coefs = Coefs::new(&model, &[-1.0, 0.5, 0.5]).unwrap();
        let mut network = Network::from_edges(3, [Dyad::new(0, 1)]);
        let mut rng = Xoshiro256StarStar::seed_from_u64(1);
        let result = draw_dyadindep(
            &mut network,
            &model,
            &coefs,
            &attributes,
            &mut rng,
            &mut DrawCache::default(),
        );
        (result, network)
    };
    let (refused, network) = draw([32, 65]);
    assert!(matches!(refused, Err(Error::Unsupported(_))));
    assert_eq!(network.edges(), &[Dyad::new(0, 1)]);
    assert!(draw([32, 64]).0.is_ok());
}

#[test]
fn the_thinning_draw_refuses_dyad_dependent_terms() {
    let attributes = Attributes::new(4);
    let model = Model::new().with(Edges).with(DegRange::concurrent());
    assert!(!model.terms().all(|t| t.split().is_some()));
    let coefs = Coefs::new(&model, &[-1.0, -0.5]).unwrap();
    let mut network = Network::new(4);
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    assert_eq!(
        draw_dyadindep_thinned(&mut network, &model, &coefs, &attributes, &mut rng),
        Err(Error::NotDyadIndependent)
    );
}

/// A rate of candidates that is finite but far too large (exp(40) per dyad)
/// is refused before the network changes, where the draw would never end; a
/// dense model below the bound is drawn.
#[test]
fn a_huge_candidate_rate_is_refused() {
    let attributes = Attributes::new(5);
    let model = Model::new().with(Edges);
    let mut network = Network::from_edges(5, [Dyad::new(0, 1)]);
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    let huge = Coefs::new(&model, &[40.0]).unwrap();
    assert!(matches!(
        draw_dyadindep_thinned(&mut network, &model, &huge, &attributes, &mut rng),
        Err(Error::Unsupported(_))
    ));
    assert_eq!(network.edges(), &[Dyad::new(0, 1)]);
    // about 22,000 candidates per dyad: every dyad is an edge
    let dense = Coefs::new(&model, &[10.0]).unwrap();
    draw_dyadindep_thinned(&mut network, &model, &dense, &attributes, &mut rng).unwrap();
    assert_eq!(network.n_edges(), 10);
}

/// A numeric nodal term with a -Inf coefficient: a dyad whose two values sum to
/// anything but 0 is never an edge, the others are edges at the rate of the
/// other terms (here, edges alone). The term's -Inf times a value of 0 must not
/// make the node weights NaN.
#[test]
fn numeric_structural_zero() {
    let n = 60u32;
    let mut attributes = Attributes::new(n as usize);
    // nodes 0-19 have value 0: only their 190 dyads can be edges
    let x = attributes
        .insert_numeric(
            "x",
            (0..n)
                .map(|v| if v < 20 { 0.0 } else { 1.0 + f64::from(v % 3) })
                .collect(),
        )
        .unwrap();
    let model = Model::new().with(Edges).with(NodeCov::new(x));
    let coefs = Coefs::new(&model, &[-1.0, f64::NEG_INFINITY]).unwrap();
    let mut rng = Xoshiro256StarStar::seed_from_u64(8);
    let mut network = Network::new(n);
    let (draws, mut edges) = (400, 0usize);
    for _ in 0..draws {
        draw_dyadindep_thinned(&mut network, &model, &coefs, &attributes, &mut rng).unwrap();
        assert!(
            network.edges().iter().all(|d| d.high() < 20),
            "an edge with a nonzero value"
        );
        edges += network.n_edges();
    }
    let p = 1.0 / (1.0 + 1f64.exp());
    let expected = 190.0 * p * f64::from(draws);
    let sd = (190.0 * p * (1.0 - p) * f64::from(draws)).sqrt();
    assert!(
        (edges as f64 - expected).abs() < 4.0 * sd,
        "{edges} edges, {expected:.0} expected"
    );
}

/// The bound's rounding slack follows the table's largest cell: a cell far
/// below it does not widen it.
#[test]
fn a_very_negative_table_cell_does_not_widen_the_slack() {
    let mut attributes = Attributes::new(2);
    let group = attributes
        .insert_categorical("group", 2, vec![0, 0])
        .unwrap();
    let model = Model::new().with(NodeMix::new(group));
    let slack = |cell: f64| {
        let coefs = Coefs::new(&model, &[0.0, 0.0, cell]).unwrap();
        let parts = EtaParts::new(&model, &attributes, &coefs);
        rounding_slack(&model, &parts, &attributes, 0.0)
    };
    assert_eq!(slack(-MAX_INPUT_MAGNITUDE).to_bits(), slack(0.0).to_bits());
}

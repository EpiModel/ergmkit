//! Each term's `eta_magnitude` bounds what it can add to a dyad's eta: the sum
//! of `|coefficient x change statistic|`, on small random networks.

use crate::compile::term::{
    AbsDiff, DegRange, Edges, Isolates, NetworkView, NodeCov, NodeFactor, NodeMatch, NodeMix, Term,
};
use crate::network::Network;
use crate::{Attributes, Dyad, Model};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

#[test]
fn a_terms_magnitude_bounds_its_part_of_every_dyads_eta() {
    let n_nodes = 8;
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    // the largest change seen of each term's statistics
    let mut largest_changes = Vec::new();
    for draw in 0..400 {
        let mut attributes = Attributes::new(n_nodes as usize);
        let group = (0..n_nodes).map(|_| rng.random_range(0..2)).collect();
        let group = attributes.insert_categorical("group", 2, group).unwrap();
        let x = (0..n_nodes)
            .map(|_| rng.random_range(-50.0..50.0))
            .collect();
        let x = attributes.insert_numeric("x", x).unwrap();
        let model = Model::new()
            .with(Edges)
            .with(NodeMatch::new(group))
            .with(NodeMatch::diff(group))
            .with(NodeMatch::among(group, &[1]))
            .with(NodeFactor::new(group))
            .with(NodeMix::new(group))
            .with(NodeCov::new(x))
            .with(AbsDiff::new(x, 0.0))
            .with(AbsDiff::new(x, 0.5))
            .with(AbsDiff::new(x, 1.0))
            .with(AbsDiff::new(x, 2.0))
            .with(DegRange::concurrent())
            .with(DegRange::at_least(1))
            .with(Isolates);
        let coefs: Vec<f64> = (0..model.len())
            .map(|_| match rng.random_range(0..8) {
                0 => 0.0,
                1 => f64::NEG_INFINITY,
                _ => rng.random_range(-3.0..3.0),
            })
            .collect();
        // from empty to complete
        let density = f64::from(draw % 5) / 4.0;
        let dyads: Vec<Dyad> = (0..n_nodes)
            .flat_map(|j| (0..j).map(move |i| Dyad::new(i, j)))
            .collect();
        let edges = dyads.iter().copied().filter(|_| rng.random_bool(density));
        let mut network = Network::from_edges(n_nodes, edges.collect::<Vec<_>>());
        network.track_degrees();
        let view = NetworkView {
            degrees: network.degrees().unwrap(),
            attributes: &attributes,
        };
        largest_changes.resize(model.n_terms(), 0.0_f64);
        for &dyad in &dyads {
            let mut changes = vec![0.0; model.len()];
            model.add_change(&view, dyad, network.contains(dyad), &mut changes);
            for (k, (term, range)) in model.terms_with_ranges().enumerate() {
                let part: f64 = changes[range.clone()]
                    .iter()
                    .zip(&coefs[range.clone()])
                    .filter(|(_, c)| c.is_finite())
                    .map(|(change, c)| (c * change).abs())
                    .sum();
                let magnitude = term.eta_magnitude(&attributes, &coefs[range.clone()]);
                assert!(
                    part <= magnitude,
                    "{term:?}: {part} above {magnitude} at {dyad:?}"
                );
                for change in &changes[range] {
                    largest_changes[k] = largest_changes[k].max(change.abs());
                }
            }
        }
    }
    // nodefactor at two ends of one level, and the degree terms, reach 2
    for k in [4, 11, 12, 13] {
        assert_eq!(largest_changes[k].to_bits(), 2f64.to_bits(), "term {k}");
    }
}

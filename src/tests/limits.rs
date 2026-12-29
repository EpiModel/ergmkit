//! Coefficients and values at their limits give a finite linear predictor at
//! every dyad, whatever the signs.

use crate::compile::MAX_INPUT_MAGNITUDE;
use crate::compile::term::{
    AbsDiff, DegRange, Edges, Isolates, NetworkView, NodeCov, NodeFactor, NodeMatch, NodeMix,
};
use crate::network::Network;
use crate::{Attributes, Coefs, Dyad, EtaParts, Model};

#[test]
fn inputs_at_the_limits_give_a_finite_predictor() {
    let limit = MAX_INPUT_MAGNITUDE;
    let n_nodes = 8;
    let mut attributes = Attributes::new(n_nodes as usize);
    let group = (0..n_nodes).map(|v| v % 2).collect();
    let group = attributes.insert_categorical("group", 2, group).unwrap();
    let signed = (0..n_nodes)
        .map(|v| if v % 3 == 0 { -limit } else { limit })
        .collect();
    let signed = attributes.insert_numeric("signed", signed).unwrap();
    // a range of 2^32, so that pow 4 gives the largest change accepted, 2^128
    let positive = (0..n_nodes)
        .map(|v| if v % 3 == 0 { 0.0 } else { limit })
        .collect();
    let positive = attributes.insert_numeric("positive", positive).unwrap();
    let model = Model::new()
        .with(Edges)
        .with(NodeMatch::new(group))
        .with(NodeFactor::new(group))
        .with(NodeMix::new(group))
        .with(NodeCov::new(signed))
        .with(AbsDiff::new(signed, 3.0))
        .with(AbsDiff::new(positive, 4.0))
        .with(DegRange::concurrent())
        .with(Isolates);
    let dyads: Vec<Dyad> = (0..n_nodes)
        .flat_map(|j| (0..j).map(move |i| Dyad::new(i, j)))
        .collect();
    let mut network = Network::from_edges(n_nodes, dyads.iter().copied().step_by(3));
    network.track_degrees();
    let view = NetworkView {
        degrees: network.degrees().unwrap(),
        attributes: &attributes,
    };
    for signs in [[1.0, 1.0], [-1.0, -1.0], [1.0, -1.0], [-1.0, 1.0]] {
        let values: Vec<f64> = (0..model.len()).map(|k| signs[k % 2] * limit).collect();
        let coefs = Coefs::new(&model, &values).unwrap();
        let parts = EtaParts::new(&model, &attributes, &coefs);
        let mut changes = vec![0.0; model.len()];
        for &dyad in &dyads {
            let eta = parts.eta(&model, &view, dyad, network.contains(dyad), &mut changes);
            assert!(eta.is_finite(), "{eta} at {dyad:?}, signs {signs:?}");
        }
    }
}

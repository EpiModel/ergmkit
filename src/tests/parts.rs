//! The decomposition and the parts of a model's linear predictor: which part
//! each term goes to, the decomposition made from a spec without a population,
//! and the chain on parts against the per-term linear predictor.

use super::tergm;
use crate::compile::parts::{EtaDecomposition, MAX_TYPES, Part};
use crate::compile::term::{DegRange, Edges, NetworkView, NodeCov, NodeFactor, NodeMatch, Term};
use crate::engine::DiscordTnt;
use crate::{
    Attributes, Coefs, Dyad, DynamicNetwork, EtaParts, Model, StergmEtaParts, StergmModel,
    TergmControl,
};
#[cfg(feature = "serde")]
use crate::{ModelSpec, compile::parts::TableAttribute};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

/// The crate's reference spec: every term, a numeric attribute, `blocks()`.
#[cfg(feature = "serde")]
fn example() -> ModelSpec {
    serde_json::from_str(include_str!("../../examples/spec-example.json")).unwrap()
}

#[cfg(feature = "serde")]
#[test]
fn decomposition_from_a_spec() {
    use Part::{Constant, Nodal, Residual, Table};
    let spec = example();
    let n = spec.n_stats().unwrap();
    let decomposition = spec.eta_decomposition(&vec![0.5; n]).unwrap();
    // edges, nodematch(age.grp, diff), nodefactor(race), nodematch(race, levels), nodemix(role.class),
    // nodecov(age), absdiff(age), concurrent, degrange(from = 3), isolates, then blocks() as a nodemix
    let expected = [
        Constant, Table, Nodal, Table, Table, Nodal, Residual, Residual, Residual, Residual, Table,
    ];
    assert_eq!(decomposition.parts, expected);
    let attribute = |name: &str, levels| TableAttribute {
        name: name.into(),
        levels,
    };
    assert_eq!(
        decomposition.table,
        [
            attribute("age.grp", 5),
            attribute("race", 3),
            attribute("role.class", 3)
        ]
    );
    assert_eq!(decomposition.n_types(), 45);
}

#[cfg(feature = "serde")]
#[test]
fn a_numeric_nodal_term_at_minus_inf_is_residual() {
    let spec = example();
    let mut values = vec![0.5; spec.n_stats().unwrap()];
    values[spec
        .names()
        .unwrap()
        .iter()
        .position(|s| s == "nodecov.age")
        .unwrap()] = f64::NEG_INFINITY;
    assert_eq!(
        spec.eta_decomposition(&values).unwrap().parts[5],
        Part::Residual
    );
}

#[test]
fn too_many_types_go_to_the_remainder() {
    let mut attributes = Attributes::new(4);
    let big = attributes
        .insert_categorical("big", MAX_TYPES as u32 + 1, vec![0, 1, 2, 3])
        .unwrap();
    let model = Model::new().with(Edges).with(NodeMatch::new(big));
    let decomposition = EtaDecomposition::new(
        &model,
        &attributes,
        &Coefs::new(&model, &[-1.0, 0.5]).unwrap(),
    );
    assert_eq!(decomposition.parts, [Part::Constant, Part::Residual]);
    assert_eq!(decomposition.n_types(), 0);
}

/// `nodematch` on the first 64 levels of 65 is not `nodematch` on every level:
/// a match on the last level does not count.
#[test]
fn nodematch_among_64_levels_of_65() {
    let mut attributes = Attributes::new(4);
    let a = attributes
        .insert_categorical("a", 65, vec![63, 63, 64, 64])
        .unwrap();
    let levels: Vec<u32> = (0..64).collect();
    let term = NodeMatch::among(a, &levels);
    let view = NetworkView {
        degrees: &[0; 4],
        attributes: &attributes,
    };
    let change = |term: NodeMatch, i, j| {
        let mut out = vec![0.0];
        term.add_change(&view, Dyad::new(i, j), false, &mut out);
        out
    };
    assert_eq!(change(term, 0, 1), [1.0]);
    assert_eq!(change(term, 2, 3), [0.0]);
    assert_eq!(change(term, 1, 2), [0.0]);
    // every level
    assert_eq!(change(NodeMatch::new(a), 2, 3), [1.0]);
}

/// A population of `n` with an age group (5), a race (3), a degree class (3)
/// and a numeric age.
fn population(n: u32) -> Attributes {
    let mut rng = Xoshiro256StarStar::seed_from_u64(11);
    let mut attributes = Attributes::new(n as usize);
    for (name, levels) in [("age.grp", 5), ("race", 3), ("deg", 3)] {
        attributes
            .insert_categorical(
                name,
                levels,
                (0..n).map(|_| rng.random_range(0..levels)).collect(),
            )
            .unwrap();
    }
    attributes
        .insert_numeric(
            "age",
            (0..n).map(|_| 18.0 + 40.0 * rng.random::<f64>()).collect(),
        )
        .unwrap();
    attributes
}

fn stergm(attributes: &Attributes) -> StergmModel {
    let (age, race, deg) = (
        attributes.get_categorical("age.grp").unwrap(),
        attributes.get_categorical("race").unwrap(),
        attributes.get_categorical("deg").unwrap(),
    );
    let formation = Model::new()
        .with(Edges)
        .with(NodeMatch::diff(age))
        .with(NodeFactor::new(race))
        .with(NodeFactor::new(deg))
        .with(NodeCov::new(attributes.get_numeric("age").unwrap()))
        .with(DegRange::concurrent());
    StergmModel {
        formation,
        persistence: Some(Model::new().with(Edges).with(NodeMatch::new(race))),
    }
}

// edges, nodematch(age.grp, diff) (5), nodefactor(race) (3), nodefactor(deg) (3), nodecov(age), concurrent
const FORM: [f64; 14] = [
    -6.0, 0.8, 0.5, 0.3, 0.1, -0.2, 0.0, 0.4, -0.3, 0.0, 0.2, 0.1, 0.01, -1.0,
];
const PERS: [f64; 2] = [3.0, 0.5];

/// The MH proposals and edges of `steps` steps, from the same start and seed.
fn chain(
    parts: &StergmEtaParts,
    model: &StergmModel,
    attributes: &Attributes,
    steps: u32,
) -> Vec<(u32, usize)> {
    let control = TergmControl {
        min_proposals: 2_000,
        max_proposals: 50_000,
        pval: 0.5,
        add: 1.0,
    };
    let (proposal, mut stop) = (DiscordTnt::new(0.5).unwrap(), tergm(control));
    let mut dynamic_network = DynamicNetwork::new(
        attributes.n_nodes() as u32,
        (0..200).map(|v| Dyad::new(2 * v, 2 * v + 1)),
    );
    let mut rng = Xoshiro256StarStar::seed_from_u64(3);
    (0..steps)
        .map(|_| {
            let k = dynamic_network
                .step_chain(model, parts, attributes, &proposal, &mut stop, &mut rng);
            (k, dynamic_network.network().n_edges())
        })
        .collect()
}

#[test]
fn the_parts_give_the_per_term_chain() {
    let attributes = population(800);
    let model = stergm(&attributes);
    let coefs = model.coefs(&FORM, Some(&PERS)).unwrap();
    let per_term = |m: &Model, c: &Coefs| {
        EtaParts::with_decomposition(EtaDecomposition::residual(m), m, &attributes, c)
    };
    let reference = StergmEtaParts::from_parts(
        per_term(&model.formation, coefs.formation()),
        Some(per_term(
            model.persistence.as_ref().unwrap(),
            coefs.persistence().unwrap(),
        )),
    );
    assert_eq!(
        chain(
            &StergmEtaParts::new(&model, &coefs, &attributes),
            &model,
            &attributes,
            6
        ),
        chain(&reference, &model, &attributes, 6)
    );
}

#[test]
fn a_node_type_and_its_codes_are_inverse() {
    let attributes = population(300);
    let (age, race) = (
        attributes.get_categorical("age.grp").unwrap(),
        attributes.get_categorical("race").unwrap(),
    );
    let model = Model::new()
        .with(Edges)
        .with(NodeMatch::diff(age))
        .with(NodeMatch::new(race));
    let coefs = Coefs::new(&model, &[-5.0, 0.5, 0.4, 0.3, 0.2, 0.1, 0.6]).unwrap();
    let parts = EtaParts::new(&model, &attributes, &coefs);
    let decomposition = parts.decomposition();
    assert_eq!(decomposition.n_types(), 15);
    let mut seen = [false; 15];
    for v in 0..300 {
        let ty = usize::from(parts.types()[v as usize]);
        let codes: Vec<u32> = decomposition
            .table
            .iter()
            .map(|a| attributes.codes(attributes.get_categorical(&a.name).unwrap().id)[v as usize])
            .collect();
        assert_eq!(decomposition.codes_of_type(ty), codes);
        seen[ty] = true;
    }
    assert!(seen.iter().all(|&s| s), "every type has a node");
}

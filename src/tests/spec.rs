//! Models built from specs are the models built by hand.

use super::{StepFresh, tergm};
use crate::compile::term::{DegRange, Edges, NodeFactor, NodeMatch};
use crate::engine::DiscordTnt;
use crate::spec::attribute_table;
use crate::{
    AttributeColumn, AttributeSpec, DynamicNetwork, Model, ModelSpec, StergmModel, TergmControl,
    TermSpec,
};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

/// EpiModelHIV-p's main network as a spec: the same model as built from its
/// terms by hand, so the same chain from the same seed.
#[test]
#[allow(clippy::too_many_lines)] // the spec and the hand-written model side by side
fn spec_model_gives_the_hand_written_chain() {
    let levels = |k: u32| (0..k).map(|l| l.to_string()).collect::<Vec<_>>();
    let cat = |name: &str, k: u32| AttributeSpec {
        name: name.into(),
        levels: levels(k),
        numeric: false,
    };
    let attributes = vec![
        cat("age.grp", 5),
        cat("race", 3),
        cat("deg.casl", 4),
        cat("role.class", 3),
    ];
    let formation = ModelSpec::new(
        attributes.clone(),
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch {
                attr: "age.grp".into(),
                diff: true,
                levels: None,
            },
            TermSpec::NodeFactor {
                attr: "age.grp".into(),
            },
            TermSpec::NodeMatch {
                attr: "race".into(),
                diff: false,
                levels: None,
            },
            TermSpec::NodeFactor {
                attr: "race".into(),
            },
            TermSpec::NodeFactor {
                attr: "deg.casl".into(),
            },
            TermSpec::Concurrent,
            TermSpec::DegRange { from: 3 },
            TermSpec::NodeMatch {
                attr: "role.class".into(),
                diff: true,
                levels: None,
            },
        ],
    );
    let persistence = ModelSpec::new(
        attributes,
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch {
                attr: "age.grp".into(),
                diff: true,
                levels: None,
            },
        ],
    );
    let n = 1_000u32;
    let mut pop = Xoshiro256StarStar::seed_from_u64(3);
    let columns: Vec<Vec<u32>> = [5, 3, 4, 3]
        .iter()
        .map(|&k| (0..n).map(|_| pop.random_range(0..k)).collect())
        .collect();
    let names = ["age.grp", "race", "deg.casl", "role.class"];
    let columns = names
        .iter()
        .map(|&a| a.to_owned())
        .zip(columns.into_iter().map(AttributeColumn::Codes))
        .collect();
    let attrs = attribute_table(&[&formation], n as usize, columns).unwrap();
    let mut formation_coefs = vec![0.1; 24];
    formation_coefs[0] = -7.0;
    formation_coefs[19] = -1.5;
    formation_coefs[20] = f64::NEG_INFINITY;
    formation_coefs[21] = f64::NEG_INFINITY;
    formation_coefs[22] = f64::NEG_INFINITY;
    let persistence_coefs = [3.0, 0.2, 0.1, 0.0, 0.3, 0.4];

    let built = StergmModel {
        formation: formation.build(&attrs).unwrap(),
        persistence: Some(persistence.build(&attrs).unwrap()),
    };
    let (age, race, deg, role) = (
        attrs.get_categorical("age.grp").unwrap(),
        attrs.get_categorical("race").unwrap(),
        attrs.get_categorical("deg.casl").unwrap(),
        attrs.get_categorical("role.class").unwrap(),
    );
    let reference = StergmModel {
        formation: Model::new()
            .with(Edges)
            .with(NodeMatch::diff(age))
            .with(NodeFactor::new(age))
            .with(NodeMatch::new(race))
            .with(NodeFactor::new(race))
            .with(NodeFactor::new(deg))
            .with(DegRange::concurrent())
            .with(DegRange::at_least(3))
            .with(NodeMatch::diff(role)),
        persistence: Some(Model::new().with(Edges).with(NodeMatch::diff(age))),
    };
    let mut edges = Vec::new();
    for model in [&built, &reference] {
        let coefs = model
            .coefs(&formation_coefs, Some(&persistence_coefs))
            .unwrap();
        let mut rng = Xoshiro256StarStar::seed_from_u64(11);
        let mut dynamic_network = DynamicNetwork::new(n, []);
        let proposal = DiscordTnt::new(0.5).unwrap();
        let mut stop = tergm(TergmControl::default());
        let n_mh: Vec<u32> = (0..10)
            .map(|_| dynamic_network.step(model, &coefs, &attrs, &proposal, &mut stop, &mut rng))
            .collect();
        edges.push((n_mh, dynamic_network.network().edges().to_vec()));
    }
    assert!(edges[0].1.len() > 1, "{} edges", edges[0].1.len());
    assert_eq!(edges[0], edges[1]);
}

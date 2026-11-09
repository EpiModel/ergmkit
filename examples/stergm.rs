//! A STERGM with an age-group mixing term, one year of weekly steps (the README's example).

use ergmkit::SeedableRng;
use ergmkit::{AttrColumn, AttrSpec, CompiledStergm, Control, ModelSpec, Rng, TermSpec};

fn main() {
    let n = 1_000;
    let age = AttrSpec::categorical("age.grp", &["1", "2", "3", "4", "5"]);

    // formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
    // persistence: ~ edges
    let formation = ModelSpec::new(
        vec![age],
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch {
                attr: "age.grp".into(),
                diff: false,
                levels: None,
            },
            TermSpec::NodeFactor {
                attr: "age.grp".into(),
            },
            TermSpec::Concurrent,
        ],
    );
    let persistence = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    // nodefactor keeps every level (5 statistics): a level the fit drops gets 0
    let form_coefs = [-10.0, 1.0, 0.0, 0.1, -0.2, 0.0, 0.1, -1.0];

    let codes = AttrColumn::Codes((0..n).map(|v| v % 5).collect());
    let mut model = CompiledStergm::new(
        (&formation, &form_coefs),
        Some((&persistence, &[3.0])),
        n,
        vec![("age.grp".into(), codes)],
        [],
        Control::default(),
    )
    .expect("a valid model");
    let mut rng = Rng::seed_from_u64(1);
    for _ in 0..52 {
        model.step(&mut rng).expect("a step");
    }
    println!("{} edges", model.network().n_edges());
}

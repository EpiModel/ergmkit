//! A STERGM with an age-group mixing term, one year of weekly steps (the README's example).

use ergmkit::rand::SeedableRng;
use ergmkit::{
    AttributeColumn, AttributeSpec, CompiledStergm, Control, ModelInput, ModelSpec, TermSpec,
};
use rand_xoshiro::Xoshiro256StarStar;

fn main() {
    let n = 1_000;
    let age = AttributeSpec::categorical("age.grp", &["1", "2", "3", "4", "5"]);

    // formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
    // persistence: ~ edges
    let formation = ModelSpec::new(
        vec![age],
        vec![
            TermSpec::Edges,
            TermSpec::nodematch("age.grp"),
            TermSpec::nodefactor("age.grp"),
            TermSpec::Concurrent,
        ],
    );
    let persistence = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    // nodefactor keeps every level (5 statistics): a level the fit drops gets 0
    let formation_coefs = [-10.0, 1.0, 0.0, 0.1, -0.2, 0.0, 0.1, -1.0];

    let codes = AttributeColumn::Codes((0..n).map(|v| v % 5).collect());
    let mut model = CompiledStergm::new(
        ModelInput::new(&formation, &formation_coefs),
        Some(ModelInput::new(&persistence, &[3.0])),
        n,
        vec![("age.grp".into(), codes)],
        [],
        Control::default(),
    )
    .expect("a valid model");
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    for _ in 0..52 {
        model.step(&mut rng).expect("a step");
    }
    println!("{} edges", model.network().n_edges());
}

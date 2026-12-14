//! A model from its JSON spec (`examples/spec-example.json`, the reference example of the format): its
//! statistics, one coefficient for each in their order, then one year of weekly STERGM steps on a random
//! population.
//!
//! `cargo run --example spec --features serde`

use ergmkit::{AttributeColumn, Columns, CompiledStergm, Control, ModelInput, ModelSpec, TermSpec};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

fn main() {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/examples/spec-example.json"
    ))
    .expect("the example spec");
    let formation: ModelSpec = serde_json::from_str(&text).expect("a model spec");
    let n_stats = formation.n_stats().expect("a valid spec");
    println!("{n_stats} statistics");

    // a fit's coefficients, one per statistic in the spec's order; 0 for those the fit does not have
    let mut formation_coefs = vec![0.0; n_stats];
    formation_coefs[0] = -9.0; // edges
    formation_coefs[9] = 0.5; // nodematch(race, levels), after edges and 5 + 3 levels
    formation_coefs[17] = -0.4; // absdiff(age, pow = 0.5), after nodemix's 6 pairs and nodecov
    formation_coefs[18] = -1.0; // concurrent
    formation_coefs[19] = f64::NEG_INFINITY; // degrange(from = 3): a degree cap of 2

    // persistence ~ edges, on the same attributes
    let persistence = ModelSpec::new(formation.attributes.clone(), vec![TermSpec::Edges]);

    // a population: codes into each categorical attribute's levels, values of the numeric one
    let n = 500u32;
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    let columns: Columns = formation
        .attributes
        .iter()
        .map(|a| {
            let column = if a.numeric {
                AttributeColumn::Values((0..n).map(|_| 18.0 + 47.0 * rng.random::<f64>()).collect())
            } else {
                AttributeColumn::Codes(
                    (0..n)
                        .map(|_| rng.random_range(0..a.levels.len() as u32))
                        .collect(),
                )
            };
            (a.name.clone(), column)
        })
        .collect();

    let mut model = CompiledStergm::new(
        ModelInput::new(&formation, &formation_coefs),
        Some(ModelInput::new(&persistence, &[19f64.ln()])),
        n,
        columns,
        [],
        Control::default(),
    )
    .expect("a valid model");
    for _ in 0..52 {
        model.step(&mut rng).expect("a step");
    }
    println!("{} edges after 52 steps", model.network().n_edges());
}

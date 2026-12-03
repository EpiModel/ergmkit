//! A model from its JSON spec (`examples/spec-example.json`, the reference example of the format): its
//! statistics, coefficients by name, then one year of weekly STERGM steps on a random population.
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
    let names = formation.names().expect("a valid spec");
    println!("{} statistics: {}", names.len(), names.join(" "));

    // a fit's coefficients, by ergm's names; the statistics it does not name get 0
    let fit = [
        ("edges", -9.0),
        ("nodematch.race", 0.5),
        ("absdiff0.5.age", -0.4),
        ("concurrent", -1.0),
    ];
    let mut fit: Vec<(&str, f64)> = fit.to_vec();
    fit.push(("deg3+", f64::NEG_INFINITY)); // a degree cap of 2
    let (fit_names, fit_values): (Vec<&str>, Vec<f64>) = fit.into_iter().unzip();
    let formation_coefs = formation
        .coefs_by_name(&fit_names, &fit_values)
        .expect("coefficients");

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

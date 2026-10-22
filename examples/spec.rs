//! A model from its JSON spec (`examples/spec-example.json`, the reference example of the format): its
//! statistics, coefficients by name, then one year of weekly STERGM steps on a random population.
//!
//! `cargo run --example spec --features serde`

use ergmkit::{
    AttrColumn, DiscordTnt, DynNet, ModelSpec, Rng, StergmModel, TergmControl, TergmStop, TermSpec,
};

fn main() {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/spec-example.json"))
        .expect("the example spec");
    let formation: ModelSpec = serde_json::from_str(&text).expect("a model spec");
    let names = formation.names().expect("a valid spec");
    println!("{} statistics: {}", names.len(), names.join(" "));

    // a fit's coefficients, by ergm's names; the statistics it does not name get 0
    let fit = [("edges", -9.0), ("nodematch.race", 0.5), ("absdiff0.5.age", -0.4), ("concurrent", -1.0)];
    let mut fit: Vec<(&str, f64)> = fit.to_vec();
    fit.push(("deg3+", f64::NEG_INFINITY)); // a degree cap of 2
    let (fit_names, fit_values): (Vec<&str>, Vec<f64>) = fit.into_iter().unzip();
    let form_coefs = formation.coefs_by_name(&fit_names, &fit_values).expect("coefficients");

    // persistence ~ edges, on the same attributes
    let persistence = ModelSpec::new(formation.attributes.clone(), vec![TermSpec::Edges]);

    // a population: codes into each categorical attribute's levels, values of the numeric one
    let n = 500u32;
    let mut rng = Rng::seed_from(1);
    let columns: Vec<AttrColumn> = formation
        .attributes
        .iter()
        .map(|a| {
            if a.numeric {
                AttrColumn::Values((0..n).map(|_| 18.0 + 47.0 * rng.unif()).collect())
            } else {
                AttrColumn::Codes((0..n).map(|_| rng.below(a.levels.len() as u32)).collect())
            }
        })
        .collect();
    let attrs = formation.attributes(n as usize, columns).expect("attributes");

    let model = StergmModel {
        formation: formation.build(&attrs).expect("the formation model"),
        persistence: Some(persistence.build(&attrs).expect("the persistence model")),
    };
    let coefs = model
        .coefs(&formation.model_coefs(&form_coefs).expect("blocks"), Some(&[19f64.ln()]))
        .expect("coefficients");
    let mut dn = DynNet::new(n, []);
    let proposal = DiscordTnt::new(0.5).expect("discordance fraction");
    let mut stop = TergmStop::new(TergmControl::default()).expect("control");
    for _ in 0..52 {
        dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng);
    }
    println!("{} edges after 52 steps", dn.network().n_edges());
}

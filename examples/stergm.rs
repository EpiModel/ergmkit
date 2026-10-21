//! A STERGM with an age-group mixing term, one year of weekly steps (the README's example).

use ergmkit::term::{DegRange, Edges, NodeFactor, NodeMatch};
use ergmkit::{Attributes, DiscordTnt, DynNet, Model, Rng, StergmModel, TergmControl, TergmStop};

fn main() {
    let n = 1_000;
    let mut attrs = Attributes::new(n);
    let age = attrs.insert("age.grp", 5, (0..n as u32).map(|v| v % 5).collect()).unwrap();

    // formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
    // persistence: ~ edges
    let model = StergmModel {
        formation: Model::new()
            .with(Edges)
            .with(NodeMatch::new(age))
            .with(NodeFactor::new(age))
            .with(DegRange::concurrent()),
        persistence: Some(Model::new().with(Edges)),
    };
    // nodefactor keeps every level (5 statistics): a level the fit drops gets 0
    let coefs = model.coefs(&[-10.0, 1.0, 0.0, 0.1, -0.2, 0.0, 0.1, -1.0], Some(&[3.0])).unwrap();

    let mut rng = Rng::seed_from(1);
    let mut dn = DynNet::new(n as u32, []);
    let proposal = DiscordTnt::new(0.5).unwrap();
    let mut stop = TergmStop::new(TergmControl::default()).unwrap();
    for _ in 0..52 {
        dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng);
    }
    println!("{} edges", dn.network().n_edges());
}

//! The plan and the parts of a model's linear predictor: which part each term
//! goes to, the plan made from a spec without a population, parts computed
//! elsewhere and checked, and the stateless step on parts.

use ergmkit::term::{DegRange, Edges, NodeCov, NodeFactor, NodeMatch};
use ergmkit::{
    Attributes, Coefs, DiscordTnt, Dyad, DynNet, Error, MAX_TYPES, Model, Part, Parts, Plan, Rng,
    StergmModel, StergmParts, TergmControl, TergmStop,
};
#[cfg(feature = "serde")]
use ergmkit::{ModelSpec, TableAttr};

/// The crate's reference spec: every term, a numeric attribute, `blocks()`.
#[cfg(feature = "serde")]
fn example() -> ModelSpec {
    serde_json::from_str(include_str!("../examples/spec-example.json")).unwrap()
}

#[cfg(feature = "serde")]
#[test]
fn plan_from_a_spec() {
    use Part::{Constant, Nodal, Residual, Table};
    let spec = example();
    let n = spec.n_stats().unwrap();
    let plan = spec.plan(&vec![0.5; n]).unwrap();
    // edges, nodematch(age.grp, diff), nodefactor(race), nodematch(race, levels), nodemix(role.class),
    // nodecov(age), absdiff(age), concurrent, degrange(from = 3), isolates, then blocks() as a nodemix
    let expected =
        [Constant, Table, Nodal, Table, Table, Nodal, Residual, Residual, Residual, Residual, Table];
    assert_eq!(plan.parts, expected);
    let attr = |name: &str, levels| TableAttr { name: name.into(), levels };
    assert_eq!(plan.table, [attr("age.grp", 5), attr("race", 3), attr("role.class", 3)]);
    assert_eq!(plan.n_types(), 45);
    // a plan is data: it goes through JSON unchanged
    let json = serde_json::to_string(&plan).unwrap();
    assert!(json.contains("\"constant\""), "{json}");
    assert_eq!(serde_json::from_str::<Plan>(&json).unwrap(), plan);
}

#[cfg(feature = "serde")]
#[test]
fn a_numeric_nodal_term_at_minus_inf_is_residual() {
    let spec = example();
    let mut values = vec![0.5; spec.n_stats().unwrap()];
    values[spec.names().unwrap().iter().position(|s| s == "nodecov.age").unwrap()] = f64::NEG_INFINITY;
    assert_eq!(spec.plan(&values).unwrap().parts[5], Part::Residual);
}

#[test]
fn too_many_types_go_to_the_remainder() {
    let mut attrs = Attributes::new(4);
    let big = attrs.insert("big", MAX_TYPES as u32 + 1, vec![0, 1, 2, 3]).unwrap();
    let model = Model::new().with(Edges).with(NodeMatch::new(big));
    let plan = Plan::new(&model, &attrs, &Coefs::new(&model, &[-1.0, 0.5]).unwrap());
    assert_eq!(plan.parts, [Part::Constant, Part::Residual]);
    assert_eq!(plan.n_types(), 0);
}

/// A population of `n` with an age group (5), a race (3), a degree class (3)
/// and a numeric age.
fn population(n: u32) -> Attributes {
    let mut rng = Rng::seed_from(11);
    let mut attrs = Attributes::new(n as usize);
    for (name, levels) in [("age.grp", 5), ("race", 3), ("deg", 3)] {
        attrs.insert(name, levels, (0..n).map(|_| rng.below(levels)).collect()).unwrap();
    }
    attrs.insert_numeric("age", (0..n).map(|_| 18.0 + 40.0 * rng.unif()).collect()).unwrap();
    attrs
}

fn stergm(attrs: &Attributes) -> StergmModel {
    let (age, race, deg) =
        (attrs.get("age.grp").unwrap(), attrs.get("race").unwrap(), attrs.get("deg").unwrap());
    let formation = Model::new()
        .with(Edges)
        .with(NodeMatch::diff(age))
        .with(NodeFactor::new(race))
        .with(NodeFactor::new(deg))
        .with(NodeCov::new(attrs.get_numeric("age").unwrap()))
        .with(DegRange::concurrent());
    StergmModel { formation, persistence: Some(Model::new().with(Edges).with(NodeMatch::new(race))) }
}

// edges, nodematch(age.grp, diff) (5), nodefactor(race) (3), nodefactor(deg) (3), nodecov(age), concurrent
const FORM: [f64; 14] = [-6.0, 0.8, 0.5, 0.3, 0.1, -0.2, 0.0, 0.4, -0.3, 0.0, 0.2, 0.1, 0.01, -1.0];
const PERS: [f64; 2] = [3.0, 0.5];

/// The MH proposals and edges of `steps` steps, from the same start and seed.
fn chain(parts: &StergmParts, model: &StergmModel, attrs: &Attributes, steps: u32) -> Vec<(u32, usize)> {
    let control = TergmControl { min_steps: 2_000, max_steps: 50_000, pval: 0.5, add: 1.0 };
    let (proposal, mut stop) = (DiscordTnt::new(0.5).unwrap(), TergmStop::new(control).unwrap());
    let mut dn = DynNet::new(attrs.n_nodes() as u32, (0..200).map(|v| Dyad::new(2 * v, 2 * v + 1)));
    let mut rng = Rng::seed_from(3);
    (0..steps)
        .map(|_| {
            let k = dn.step_parts(model, parts, attrs, &proposal, &mut stop, &mut rng);
            (k, dn.network().n_edges())
        })
        .collect()
}

#[test]
fn parts_from_values_run_the_same_chain() {
    let attrs = population(800);
    let model = stergm(&attrs);
    let coefs = model.coefs(&FORM, Some(&PERS)).unwrap();
    let parts = StergmParts::new(&model, &coefs, &attrs);
    // the same values, given from outside
    let copy = |p: &Parts, m: &Model, c: &Coefs| {
        Parts::from_values(
            m,
            &attrs,
            c,
            p.constant(),
            p.nodal().to_vec(),
            p.types().to_vec(),
            p.table().to_vec(),
        )
        .unwrap()
    };
    let pers = model.persistence.as_ref().unwrap();
    let external = StergmParts::from_parts(
        copy(parts.formation(), &model.formation, coefs.formation()),
        Some(copy(parts.persistence().unwrap(), pers, coefs.persistence().unwrap())),
    );
    let reference = chain(&parts, &model, &attrs, 6);
    assert_eq!(chain(&external, &model, &attrs, 6), reference);
    assert!(reference.last().unwrap().1 > 100, "{reference:?}");

    // checked: lengths, types, NaN and +Inf
    let (m, c, p) = (&model.formation, coefs.formation(), parts.formation());
    let bad = |nodal: Vec<f64>, types: Vec<u16>, table: Vec<f64>| {
        matches!(
            Parts::from_values(m, &attrs, c, p.constant(), nodal, types, table),
            Err(Error::InvalidParts(_))
        )
    };
    let (nodal, types, table) = (p.nodal().to_vec(), p.types().to_vec(), p.table().to_vec());
    assert!(bad(nodal[1..].to_vec(), types.clone(), table.clone()));
    assert!(bad(nodal.clone(), vec![5; types.len()], table.clone()));
    assert!(bad(nodal.clone(), types.clone(), table[1..].to_vec()));
    let mut nan = nodal.clone();
    nan[3] = f64::NAN;
    assert!(bad(nan, types.clone(), table.clone()));
    assert!(!bad(nodal, types, table));
}

#[test]
fn the_stateless_step_is_the_per_term_predictor() {
    let attrs = population(800);
    let model = stergm(&attrs);
    let coefs = model.coefs(&FORM, Some(&PERS)).unwrap();
    let per_term = |m: &Model, c: &Coefs| Parts::with_plan(Plan::residual(m), m, &attrs, c);
    let reference = StergmParts::from_parts(
        per_term(&model.formation, coefs.formation()),
        Some(per_term(model.persistence.as_ref().unwrap(), coefs.persistence().unwrap())),
    );
    assert_eq!(
        chain(&StergmParts::new(&model, &coefs, &attrs), &model, &attrs, 6),
        chain(&reference, &model, &attrs, 6)
    );
}

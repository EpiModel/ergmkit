//! Compiled models, built from specs, give the chains of the per-term linear
//! predictor (every term evaluated at each toggle,
//! `EtaDecomposition::residual`) on models built by hand: the same MH
//! proposals and edges, step after step, while coefficients, attributes and
//! the population change (the compiled model given each population, the
//! reference rebuilt).

use super::{surviving_edges, tergm};
use crate::compile::parts::EtaDecomposition;
use crate::compile::term::{AbsDiff, DegRange, Edges, NodeCov, NodeFactor, NodeMatch, NodeMix};
use crate::engine::DiscordTnt;
use crate::{
    AttributeColumn, AttributeSpec, Attributes, Coefs, Columns, CompiledStergm, Control, Dyad,
    DynamicNetwork, EtaParts, Model, ModelInput, ModelSpec, Sampler, StergmEtaParts, StergmModel,
    StopControl, TergmControl, TermSpec,
};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

const LEVELS: [(&str, u32); 5] = [
    ("age.grp", 5),
    ("race", 3),
    ("deg", 4),
    ("role", 3),
    ("big", 1500),
];

struct Population {
    codes: Vec<Vec<u32>>,
    age: Vec<f64>,
    rng: Xoshiro256StarStar,
}

impl Population {
    fn new(n: u32, seed: u64) -> Self {
        let mut rng = Xoshiro256StarStar::seed_from_u64(seed);
        let codes = LEVELS
            .iter()
            .map(|&(_, l)| (0..n).map(|_| rng.random_range(0..l)).collect())
            .collect();
        let age = (0..n).map(|_| 15.0 + 50.0 * rng.random::<f64>()).collect();
        Self { codes, age, rng }
    }

    fn n(&self) -> u32 {
        self.codes[0].len() as u32
    }

    fn attributes(&self) -> Attributes {
        let mut attributes = Attributes::new(self.n() as usize);
        for (&(name, levels), codes) in LEVELS.iter().zip(&self.codes) {
            attributes
                .insert_categorical(name, levels, codes.clone())
                .unwrap();
        }
        attributes.insert_numeric("age", self.age.clone()).unwrap();
        attributes
    }

    /// The columns the specs read: the categorical ones (without `big`
    /// unless `big`), then `age`.
    fn columns(&self, big: bool) -> Columns {
        let mut columns: Columns = LEVELS
            .iter()
            .zip(&self.codes)
            .filter(|((name, _), _)| big || *name != "big")
            .map(|(&(name, _), codes)| (name.to_owned(), AttributeColumn::Codes(codes.clone())))
            .collect();
        columns.push(("age".to_owned(), AttributeColumn::Values(self.age.clone())));
        columns
    }

    /// Deletes `n_deleted` nodes and adds `n_add` after the others: the
    /// deleted ids.
    fn churn(&mut self, n_deleted: u32, n_add: u32) -> Vec<u32> {
        let mut ids = Vec::new();
        while ids.len() < n_deleted as usize {
            let id = self.rng.random_range(0..self.n());
            if !ids.contains(&id) {
                ids.push(id);
            }
        }
        let keep = |v: usize| !ids.contains(&(v as u32));
        for (codes, &(_, levels)) in self.codes.iter_mut().zip(&LEVELS) {
            *codes = codes
                .iter()
                .enumerate()
                .filter(|&(v, _)| keep(v))
                .map(|(_, &c)| c)
                .collect();
            let added: Vec<u32> = (0..n_add)
                .map(|_| self.rng.random_range(0..levels))
                .collect();
            codes.extend(&added);
        }
        self.age = self
            .age
            .iter()
            .enumerate()
            .filter(|&(v, _)| keep(v))
            .map(|(_, &a)| a)
            .collect();
        let added: Vec<f64> = (0..n_add)
            .map(|_| 15.0 + 50.0 * self.rng.random::<f64>())
            .collect();
        self.age.extend(&added);
        ids
    }

    /// Redraws the degree attribute of about one node in ten.
    fn redraw_deg(&mut self) {
        for c in &mut self.codes[2] {
            if self.rng.random::<f64>() < 0.1 {
                *c = self.rng.random_range(0..4);
            }
        }
    }
}

/// A main-network-like formation model (every kind of term) and age-mixing
/// persistence; `big` adds a nodematch on 1500 levels (too many types for a
/// table: evaluated per toggle).
fn model(attributes: &Attributes, big: bool) -> StergmModel {
    let (age, race, deg, role) = (
        attributes.get_categorical("age.grp").unwrap(),
        attributes.get_categorical("race").unwrap(),
        attributes.get_categorical("deg").unwrap(),
        attributes.get_categorical("role").unwrap(),
    );
    let x = attributes.get_numeric("age").unwrap();
    let mut formation = Model::new()
        .with(Edges)
        .with(NodeMatch::diff(age))
        .with(NodeFactor::new(age))
        .with(NodeMatch::new(race))
        .with(NodeMix::new(race))
        .with(NodeFactor::new(deg))
        .with(DegRange::concurrent())
        .with(DegRange::at_least(3))
        .with(NodeCov::new(x))
        .with(AbsDiff::new(x, 0.5))
        .with(NodeMatch::diff(role));
    if big {
        formation = formation.with(NodeMatch::new(attributes.get_categorical("big").unwrap()));
    }
    StergmModel {
        formation,
        persistence: Some(Model::new().with(Edges).with(NodeMatch::diff(age))),
    }
}

/// The specs of [`model`].
fn specs(big: bool) -> (ModelSpec, ModelSpec) {
    let levels = |k: u32| (0..k).map(|l| l.to_string()).collect::<Vec<_>>();
    let mut attributes: Vec<AttributeSpec> = LEVELS
        .iter()
        .filter(|(name, _)| big || *name != "big")
        .map(|&(name, k)| AttributeSpec {
            name: name.to_owned(),
            levels: levels(k),
            numeric: false,
        })
        .collect();
    attributes.push(AttributeSpec::numeric("age"));
    let attr = |name: &str| name.to_owned();
    let mut terms = vec![
        TermSpec::Edges,
        TermSpec::NodeMatch {
            attr: attr("age.grp"),
            diff: true,
            levels: None,
        },
        TermSpec::NodeFactor {
            attr: attr("age.grp"),
        },
        TermSpec::NodeMatch {
            attr: attr("race"),
            diff: false,
            levels: None,
        },
        TermSpec::NodeMix { attr: attr("race") },
        TermSpec::NodeFactor { attr: attr("deg") },
        TermSpec::Concurrent,
        TermSpec::DegRange { from: 3 },
        TermSpec::NodeCov { attr: attr("age") },
        TermSpec::AbsDiff {
            attr: attr("age"),
            pow: 0.5,
        },
        TermSpec::NodeMatch {
            attr: attr("role"),
            diff: true,
            levels: None,
        },
    ];
    if big {
        terms.push(TermSpec::NodeMatch {
            attr: attr("big"),
            diff: false,
            levels: None,
        });
    }
    let age = AttributeSpec {
        name: attr("age.grp"),
        levels: levels(5),
        numeric: false,
    };
    let persistence = ModelSpec::new(
        vec![age],
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch {
                attr: attr("age.grp"),
                diff: true,
                levels: None,
            },
        ],
    );
    (ModelSpec::new(attributes, terms), persistence)
}

/// Formation coefficients (29 statistics: edges 0, nodematch(age, diff) 1-5,
/// nodefactor(age) 6-10, nodematch(race) 11, nodemix(race) 12-17,
/// nodefactor(deg) 18-21, concurrent 22, deg3+ 23, nodecov 24, absdiff 25,
/// nodematch(role, diff) 26-28): a degree cap of 2, two role classes that
/// cannot pair.
fn formation_coefs(rng: &mut Xoshiro256StarStar, big: bool) -> Vec<f64> {
    let mut c: Vec<f64> = (0..29).map(|_| 0.4 * (rng.random::<f64>() - 0.5)).collect();
    c[0] = -7.0;
    c[22] = -1.0;
    c[23] = f64::NEG_INFINITY;
    c[24] = 0.002;
    c[25] = -0.3;
    c[26] = f64::NEG_INFINITY;
    c[27] = f64::NEG_INFINITY;
    if big {
        c.push(0.8);
    }
    c
}

fn edges_of(network: &crate::Network) -> Vec<(u32, u32)> {
    network.edges().iter().map(|d| d.nodes()).collect()
}

fn run(big: bool, persistence: bool) {
    run_with(big, persistence, false);
}

#[allow(clippy::too_many_lines)] // one scenario of changes between steps, read top to bottom
fn run_with(big: bool, persistence: bool, separable: bool) {
    let tergm_control = TergmControl {
        min_proposals: 1_000,
        max_proposals: 20_000,
        pval: 0.2,
        add: 1.0,
    };
    let mut pop = Population::new(1_500, 4);
    let mut coef_rng = Xoshiro256StarStar::seed_from_u64(5);
    let mut formation_coefs = formation_coefs(&mut coef_rng, big);
    let persistence_coefs = [3.0, 0.2, 0.1, 0.0, 0.3, 0.4];
    let persistence_coefs = persistence.then_some(&persistence_coefs[..]);
    let discordance_fraction = if persistence { 0.5 } else { 0.0 };
    let build = |attributes: &Attributes| {
        let m = model(attributes, big);
        if persistence {
            m
        } else {
            StergmModel {
                persistence: None,
                ..m
            }
        }
    };

    let mut reference = DynamicNetwork::new(pop.n(), []);
    let (formation_spec, persistence_spec) = specs(big);
    let sampler = if separable {
        Sampler::Separable
    } else {
        Sampler::Chain
    };
    let control = Control {
        stop: StopControl::Tergm(tergm_control),
        discordance_fraction,
        sampler,
    };
    let mut compiled = CompiledStergm::new(
        ModelInput::new(&formation_spec, &formation_coefs),
        persistence_coefs.map(|p| ModelInput::new(&persistence_spec, p)),
        pop.n(),
        pop.columns(big),
        [],
        control,
    )
    .unwrap();
    let mut rng_ref = Xoshiro256StarStar::seed_from_u64(9);
    let mut rng_comp = Xoshiro256StarStar::seed_from_u64(9);
    let proposal = DiscordTnt::new(discordance_fraction).unwrap();
    let mut stop = tergm(tergm_control);
    for t in 0..16 {
        if t > 0 && t % 4 == 0 {
            let ids = pop.churn(6, 8);
            let edges = surviving_edges(reference.network(), &ids);
            reference = DynamicNetwork::new(pop.n(), edges);
        }
        if t > 0 {
            pop.redraw_deg();
            let edges: Vec<Dyad> = reference.network().edges().to_vec();
            compiled
                .replace_population(pop.n(), pop.columns(big), edges)
                .unwrap();
        }
        formation_coefs[0] += 0.02 * (f64::from(t % 5) - 2.0);
        if t == 7 {
            formation_coefs[7] += 0.3; // a nodefactor coefficient: the nodal values are recomputed
            formation_coefs[11] -= 0.2; // a nodematch one: the table is
        }
        compiled
            .set_coefs(&formation_coefs, persistence_coefs)
            .unwrap();

        let attributes = pop.attributes();
        let m = build(&attributes);
        let coefs = m.coefs(&formation_coefs, persistence_coefs).unwrap();
        let per_term = |m: &Model, c: &Coefs| {
            EtaParts::with_decomposition(EtaDecomposition::residual(m), m, &attributes, c)
        };
        let parts = StergmEtaParts::from_parts(
            per_term(&m.formation, coefs.formation()),
            m.persistence
                .as_ref()
                .zip(coefs.persistence())
                .map(|(pm, pc)| per_term(pm, pc)),
        );
        let n_ref = if separable {
            reference
                .step_separable(&m, &parts, &attributes, &mut stop, &mut rng_ref)
                .unwrap()
        } else {
            reference.step_chain(&m, &parts, &attributes, &proposal, &mut stop, &mut rng_ref)
        };
        let n_comp = compiled.step(&mut rng_comp).unwrap();
        assert_eq!(
            n_comp, n_ref,
            "MH proposals at step {t} (big {big}, persistence {persistence})"
        );
        assert_eq!(
            edges_of(compiled.network()),
            edges_of(reference.network()),
            "edges after step {t}"
        );
    }
    assert!(
        compiled.network().n_edges() > 50,
        "{} edges",
        compiled.network().n_edges()
    );
    let (types_f, _) = compiled.n_types();
    assert_eq!(types_f, if big { 0 } else { 5 * 3 * 3 });
}

#[test]
fn same_chains_as_the_step() {
    run(false, true);
}

#[test]
fn same_chains_as_the_separable_step() {
    run_with(false, true, true);
}

#[test]
fn same_chains_without_persistence() {
    run(false, false);
}

#[test]
fn same_chains_without_a_table() {
    run(true, true);
}

#[test]
fn structural_zeros_are_fixed() {
    let pop = Population::new(50, 1);
    let formation_coefs = formation_coefs(&mut Xoshiro256StarStar::seed_from_u64(5), false);
    let (formation_spec, persistence_spec) = specs(false);
    let mut c = CompiledStergm::new(
        ModelInput::new(&formation_spec, &formation_coefs),
        Some(ModelInput::new(&persistence_spec, &[3.0; 6])),
        pop.n(),
        pop.columns(false),
        [Dyad::new(0, 1)],
        Control::default(),
    )
    .unwrap();
    let mut moved = formation_coefs.clone();
    moved[23] = -2.0;
    assert!(c.set_coefs(&moved, Some(&[3.0; 6])).is_err());
    let mut wrong = formation_coefs.clone();
    wrong.pop();
    assert!(c.set_coefs(&wrong, Some(&[3.0; 6])).is_err());
    assert!(c.set_coefs(&formation_coefs, None).is_err());
    assert!(c.set_coefs(&formation_coefs, Some(&[2.0; 6])).is_ok());
}

/// A replaced population keeps the hazards of the draw by types, a level
/// without nodes included: the cache starts over only when a coefficient
/// other than a constant term's changes.
#[test]
fn a_replaced_population_keeps_the_hazards() {
    let levels = |name: &str, k: u32| AttributeSpec {
        name: name.to_owned(),
        levels: (0..k).map(|l| l.to_string()).collect(),
        numeric: false,
    };
    let spec = ModelSpec::new(
        vec![levels("race", 3), levels("deg", 4)],
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch {
                attr: "race".to_owned(),
                diff: false,
                levels: None,
            },
            TermSpec::NodeFactor {
                attr: "deg".to_owned(),
            },
        ],
    );
    let columns = |nodes: &[u32]| -> Columns {
        vec![
            (
                "race".to_owned(),
                AttributeColumn::Codes(nodes.iter().map(|v| v % 3).collect()),
            ),
            (
                "deg".to_owned(),
                AttributeColumn::Codes(nodes.iter().map(|v| (v / 3) % 4).collect()),
            ),
        ]
    };
    let control = Control {
        sampler: Sampler::Exact(crate::Draw::Types),
        ..Control::default()
    };
    let mut coefs = vec![-4.0, 0.5, 0.0, 0.1, 0.2, 0.3];
    let nodes: Vec<u32> = (0..300).collect();
    let mut model = CompiledStergm::new(
        ModelInput::new(&spec, &coefs),
        None,
        300,
        columns(&nodes),
        [],
        control,
    )
    .unwrap();
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    model.step(&mut rng).unwrap();
    assert_eq!(model.draw_cache().n_restarts(), 1);
    // fewer nodes, in reverse order: the same attribute tuples
    let others: Vec<u32> = (24..300).rev().collect();
    model
        .replace_population(276, columns(&others), [Dyad::new(0, 1)])
        .unwrap();
    // before the draw: a cache dropped by the replacement would count 0
    assert_eq!(model.draw_cache().n_restarts(), 1);
    model.step(&mut rng).unwrap();
    assert_eq!(model.draw_cache().n_restarts(), 1);
    assert!(model.network().n_edges() > 0);
    // no node at deg's top level: the code space is still the spec's
    let without_top: Vec<u32> = (0..300).filter(|v| (v / 3) % 4 != 3).collect();
    model
        .replace_population(without_top.len() as u32, columns(&without_top), [])
        .unwrap();
    model.step(&mut rng).unwrap();
    assert_eq!(model.draw_cache().n_restarts(), 1, "a level without nodes");
    model.set_coefs(&coefs, None).unwrap();
    model.step(&mut rng).unwrap();
    assert_eq!(model.draw_cache().n_restarts(), 1, "the same coefficients");
    coefs[0] -= 0.1;
    model.set_coefs(&coefs, None).unwrap();
    model.step(&mut rng).unwrap();
    assert_eq!(model.draw_cache().n_restarts(), 1, "edges alone: kept");
    assert_eq!(model.draw_cache().n_edges_changes(), 1);
    coefs[1] += 0.1;
    model.set_coefs(&coefs, None).unwrap();
    model.step(&mut rng).unwrap();
    assert_eq!(model.draw_cache().n_restarts(), 2, "nodematch: restarted");
    coefs[0] -= 0.1;
    coefs[1] += 0.1;
    model.set_coefs(&coefs, None).unwrap();
    model.step(&mut rng).unwrap();
    assert_eq!(model.draw_cache().n_restarts(), 3, "both: restarted");
}

/// New edges coefficients evaluate no pair of types again, and draw as a model
/// compiled with them, bit for bit with the same seed, whatever came before.
#[test]
fn new_edges_coefficients_keep_the_etas() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::categorical("race", &["a", "b", "c"])],
        vec![
            TermSpec::nodefactor("race"),
            TermSpec::Edges,
            TermSpec::nodematch("race"),
        ],
    );
    let control = Control {
        sampler: Sampler::Exact(crate::Draw::Types),
        ..Control::default()
    };
    let compile = |edges: f64| {
        let race = AttributeColumn::Codes((0..200).map(|v| v % 3).collect());
        CompiledStergm::new(
            ModelInput::new(&spec, &[0.2, 0.1, -0.1, edges, 0.7]),
            None,
            200,
            vec![("race".to_owned(), race)],
            [],
            control,
        )
        .unwrap()
    };
    let mut updated = compile(-4.0);
    let mut rng = Xoshiro256StarStar::seed_from_u64(11);
    updated.step(&mut rng).unwrap();
    let evaluations = updated.draw_cache().n_evaluations();
    assert_eq!(evaluations, 6, "the pairs of 3 types");
    // 2^32, the largest accepted
    for edges in [-5.0, 4_294_967_296.0, -3.3, 0.0, -4.0] {
        updated
            .set_coefs(&[0.2, 0.1, -0.1, edges, 0.7], None)
            .unwrap();
        let mut fresh = compile(edges);
        let mut fresh_rng = rng.clone();
        updated.step(&mut rng).unwrap();
        fresh.step(&mut fresh_rng).unwrap();
        assert_eq!(
            updated.network().edges(),
            fresh.network().edges(),
            "edges {edges}"
        );
    }
    assert_eq!(updated.draw_cache().n_evaluations(), evaluations);
    assert_eq!(updated.draw_cache().n_restarts(), 1);
    assert_eq!(updated.draw_cache().n_edges_changes(), 5);
}

/// After `set_coefs`, the draw by types samples as a model compiled with the
/// new coefficients, bit for bit with the same seed, from edges at 2^32.
#[test]
fn new_coefficients_draw_as_a_fresh_compile() {
    let spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let control = Control {
        sampler: Sampler::Exact(crate::Draw::Types),
        ..Control::default()
    };
    let compile = |edges: f64| {
        CompiledStergm::new(
            ModelInput::new(&spec, &[edges]),
            None,
            32,
            Vec::new(),
            [],
            control,
        )
        .unwrap()
    };
    for edges in [-40.0, 1.0] {
        let mut updated = compile(4_294_967_296.0);
        let mut rng = Xoshiro256StarStar::seed_from_u64(7);
        updated.step(&mut rng).unwrap();
        assert_eq!(updated.network().n_edges(), 496);
        updated.set_coefs(&[edges], None).unwrap();
        let mut fresh = compile(edges);
        let mut fresh_rng = rng.clone();
        updated.step(&mut rng).unwrap();
        fresh.step(&mut fresh_rng).unwrap();
        assert_eq!(updated.draw_cache().n_edges_changes(), 1, "edges {edges}");
        assert_eq!(
            updated.network().edges(),
            fresh.network().edges(),
            "edges {edges}"
        );
    }
}

/// A replaced population gives the parts of a model compiled on it, bit for
/// bit: the constant, the nodal values, the node types and the table, of
/// formation and persistence.
#[test]
fn a_replaced_population_has_the_parts_of_a_fresh_compile() {
    let (formation_spec, persistence_spec) = specs(false);
    let mut formation_coefs = formation_coefs(&mut Xoshiro256StarStar::seed_from_u64(5), false);
    let persistence_coefs = [3.0, 0.2, 0.1, 0.0, 0.3, 0.4];
    let new = |pop: &Population, coefs: &[f64]| {
        CompiledStergm::new(
            ModelInput::new(&formation_spec, coefs),
            Some(ModelInput::new(&persistence_spec, &persistence_coefs)),
            pop.n(),
            pop.columns(false),
            [],
            Control::default(),
        )
        .unwrap()
    };
    let mut pop = Population::new(400, 6);
    let mut replaced = new(&pop, &formation_coefs);
    replaced
        .step(&mut Xoshiro256StarStar::seed_from_u64(7))
        .unwrap();
    formation_coefs[7] += 0.3;
    formation_coefs[11] -= 0.2;
    replaced
        .set_coefs(&formation_coefs, Some(&persistence_coefs))
        .unwrap();
    pop.churn(30, 50);
    pop.redraw_deg();
    // the nodes in reverse order
    for codes in &mut pop.codes {
        codes.reverse();
    }
    pop.age.reverse();
    replaced
        .replace_population(pop.n(), pop.columns(false), [])
        .unwrap();
    let fresh = new(&pop, &formation_coefs);
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    let each = |c: &CompiledStergm| {
        let parts = c.parts();
        [parts.formation(), parts.persistence().unwrap()].map(|p| {
            (
                p.constant().to_bits(),
                bits(p.nodal()),
                p.types().to_vec(),
                bits(p.table()),
            )
        })
    };
    let (got, expected) = (each(&replaced), each(&fresh));
    assert_eq!(got, expected);
    assert_eq!(got[0].1.len(), 420);
    assert!(!got[0].3.is_empty() && !got[1].3.is_empty(), "tables");
}

/// A model that reads no attribute: its number of nodes is given, not
/// inferred from its (empty) attribute columns.
#[test]
fn a_population_without_attributes() {
    let spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let control = Control {
        discordance_fraction: 0.0,
        ..Control::default()
    };
    let mut c = CompiledStergm::new(
        ModelInput::new(&spec, &[-1.0]),
        None,
        10,
        Vec::new(),
        [],
        control,
    )
    .unwrap();
    c.replace_population(15, Vec::new(), [Dyad::new(0, 14)])
        .unwrap();
    assert_eq!((c.network().n_nodes(), c.n_nodes()), (15, 15));
    c.step(&mut Xoshiro256StarStar::seed_from_u64(1)).unwrap();
}

/// A separable step from a complete network, formation by MCMC: y0 has no
/// non-edge, so the formation chain makes no proposal and the step only
/// dissolves. With a -Inf persistence coefficient (every edge dissolves), the
/// acceptance of a proposal there would be NaN.
#[test]
fn a_separable_step_from_a_complete_network_only_dissolves() {
    let formation = ModelSpec::new(Vec::new(), vec![TermSpec::Edges, TermSpec::Concurrent]);
    let persistence = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let n = 5;
    let complete: Vec<Dyad> = (0..n)
        .flat_map(|i| (i + 1..n).map(move |j| Dyad::new(i, j)))
        .collect();
    let control = Control {
        sampler: Sampler::Separable,
        ..Control::default()
    };
    for (coef, seed) in [(1.0, 1), (1.0, 2), (f64::NEG_INFINITY, 3)] {
        let mut c = CompiledStergm::new(
            ModelInput::new(&formation, &[0.0, 0.0]),
            Some(ModelInput::new(&persistence, &[coef])),
            n,
            Vec::new(),
            complete.clone(),
            control,
        )
        .unwrap();
        let n_mh = c
            .step(&mut Xoshiro256StarStar::seed_from_u64(seed))
            .unwrap();
        assert_eq!(n_mh, 0);
        let left = c.network().n_edges();
        if coef == f64::NEG_INFINITY {
            assert_eq!(left, 0);
        } else {
            assert!((1..complete.len()).contains(&left), "{left} edges left");
        }
        // the next step has non-edges, and proposes
        assert!(
            c.step(&mut Xoshiro256StarStar::seed_from_u64(seed))
                .unwrap()
                > 0
        );
    }
}

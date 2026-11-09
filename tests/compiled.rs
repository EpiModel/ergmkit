//! The compiled model through the public API: an EpiModel HIV model's three
//! networks, specified as data, give the recorded reference chains (the
//! digests of the crate's internal golden test `steps`); and what a compiled
//! model refuses.

use ergmkit::SeedableRng;
use ergmkit::{
    AttrColumn, AttrSpec, Columns, CompiledStergm, Control, Draw, Dyad, Error, Mode, ModelSpec,
    Rng, StopControl, TergmControl, TermSpec,
};
use rand::RngExt;

const LEVELS: [(&str, u32); 7] = [
    ("age.grp", 5),
    ("race", 3),
    ("deg.casl", 4),
    ("deg.main", 3),
    ("role.class", 3),
    ("risk.grp", 5),
    ("deg.tot", 4),
];

fn categorical(name: &str) -> AttrSpec {
    let k = LEVELS.iter().find(|(n, _)| *n == name).unwrap().1;
    AttrSpec {
        name: name.to_owned(),
        levels: (0..k).map(|l| l.to_string()).collect(),
        numeric: false,
    }
}

fn nodematch(attr: &str, diff: bool) -> TermSpec {
    TermSpec::NodeMatch {
        attr: attr.to_owned(),
        diff,
        levels: None,
    }
}

fn nodefactor(attr: &str) -> TermSpec {
    TermSpec::NodeFactor {
        attr: attr.to_owned(),
    }
}

/// Main and casual: `~ edges + nodematch("age.grp", diff = TRUE) +
/// nodefactor("age.grp") + nodematch("race") + nodefactor("race") +
/// nodefactor(<degree attribute>) + concurrent + degrange(from = <from>) +
/// nodematch("role.class", diff = TRUE)`.
fn ongoing(degree: &str, from: u32) -> ModelSpec {
    ModelSpec::new(
        ["age.grp", "race", degree, "role.class"]
            .map(categorical)
            .to_vec(),
        vec![
            TermSpec::Edges,
            nodematch("age.grp", true),
            nodefactor("age.grp"),
            nodematch("race", false),
            nodefactor("race"),
            nodefactor(degree),
            TermSpec::Concurrent,
            TermSpec::DegRange { from },
            nodematch("role.class", true),
        ],
    )
}

/// One-off: `~ edges + nodematch("age.grp") + nodefactor("age.grp") +
/// nodematch("race") + nodefactor("race") + nodefactor("risk.grp") +
/// nodefactor("deg.tot") + nodematch("role.class", diff = TRUE)`.
fn one_off() -> ModelSpec {
    ModelSpec::new(
        ["age.grp", "race", "risk.grp", "deg.tot", "role.class"]
            .map(categorical)
            .to_vec(),
        vec![
            TermSpec::Edges,
            nodematch("age.grp", false),
            nodefactor("age.grp"),
            nodematch("race", false),
            nodefactor("race"),
            nodefactor("risk.grp"),
            nodefactor("deg.tot"),
            nodematch("role.class", true),
        ],
    )
}

/// The dissolution model of main and casual: `~ offset(edges) +
/// offset(nodematch("age.grp", diff = TRUE))`.
fn agemix() -> ModelSpec {
    ModelSpec::new(
        vec![categorical("age.grp")],
        vec![TermSpec::Edges, nodematch("age.grp", true)],
    )
}

/// FNV-1a over 64-bit words.
struct Digest(u64);

impl Digest {
    fn word(&mut self, x: u64) {
        for byte in x.to_le_bytes() {
            self.0 ^= u64::from(byte);
            self.0 = self.0.wrapping_mul(0x0100_0000_01b3);
        }
    }

    fn edges(&mut self, model: &CompiledStergm) {
        self.word(model.network().n_edges() as u64);
        for d in model.network().edges() {
            let (i, j) = d.nodes();
            self.word(u64::from(i) << 32 | u64::from(j));
        }
    }
}

/// Attribute codes of a population, kept in step with node deletions and
/// additions, drawn with its own generator (as the internal golden test).
struct Population {
    codes: Vec<Vec<u32>>,
    rng: Rng,
}

impl Population {
    fn new(n: u32, seed: u64) -> Self {
        let mut rng = Rng::seed_from_u64(seed);
        let codes = LEVELS
            .iter()
            .map(|&(_, l)| (0..n).map(|_| rng.random_range(0..l)).collect())
            .collect();
        Self { codes, rng }
    }

    fn n(&self) -> u32 {
        self.codes[0].len() as u32
    }

    /// The columns of the attributes `specs` read, from node `from` on.
    fn columns(&self, specs: &[&ModelSpec], from: usize) -> Columns {
        let read = |name: &str| {
            specs
                .iter()
                .any(|s| s.attributes.iter().any(|a| a.name == name))
        };
        LEVELS
            .iter()
            .zip(&self.codes)
            .filter(|((name, _), _)| read(name))
            .map(|(&(name, _), codes)| (name.to_owned(), AttrColumn::Codes(codes[from..].to_vec())))
            .collect()
    }

    /// Deletes `n_del` distinct nodes and adds `n_add`; returns the deleted ids.
    fn churn(&mut self, n_del: u32, n_add: u32) -> Vec<u32> {
        let mut ids = Vec::new();
        while ids.len() < n_del as usize {
            let id = self.rng.random_range(0..self.n());
            if !ids.contains(&id) {
                ids.push(id);
            }
        }
        for (codes, &(_, levels)) in self.codes.iter_mut().zip(&LEVELS) {
            let mut i = 0;
            codes.retain(|_| {
                i += 1;
                !ids.contains(&(i - 1))
            });
            codes.extend((0..n_add).map(|_| self.rng.random_range(0..levels)));
        }
        ids
    }
}

fn ongoing_coefs(n_stats: usize, degree_levels: usize, rng: &mut Rng) -> Vec<f64> {
    let mut coefs: Vec<f64> = (0..n_stats)
        .map(|_| 0.4 * (rng.random::<f64>() - 0.5))
        .collect();
    coefs[0] = -8.0;
    let concurrent = 15 + degree_levels;
    coefs[concurrent] = -1.5;
    coefs[concurrent + 1] = f64::NEG_INFINITY; // degrange(from): a degree cap
    coefs[concurrent + 2] = f64::NEG_INFINITY; // two role classes cannot pair
    coefs[concurrent + 3] = f64::NEG_INFINITY;
    coefs
}

/// 24 time steps of each network, with the edges coefficient moving between
/// steps and nodes deleted and added every 4 steps: the digests the internal
/// golden test records for the same models built term by term.
#[test]
fn specs_give_the_reference_chains() {
    let expected = [
        ("main", 1151, 9_969_091_448_756_764_238),
        ("casual", 1812, 12_560_180_262_947_479_940),
        ("one-off", 170, 1_595_691_536_577_243_520),
    ];
    let mut rng = Rng::seed_from_u64(7);
    let pers: Vec<f64> = (0..6)
        .map(|i| {
            if i == 0 {
                3.5
            } else {
                0.5 * rng.random::<f64>()
            }
        })
        .collect();
    let mut one_off_coefs: Vec<f64> = (0..23).map(|_| 0.4 * (rng.random::<f64>() - 0.5)).collect();
    one_off_coefs[0] = -9.0;
    one_off_coefs[20] = f64::NEG_INFINITY;
    one_off_coefs[21] = f64::NEG_INFINITY;
    let main = ongoing_coefs(24, 4, &mut rng);
    let casual = ongoing_coefs(23, 3, &mut rng);
    let agemix = agemix();
    let networks = [
        (
            "main",
            ongoing("deg.casl", 3),
            main,
            Some(pers.clone()),
            0.5,
        ),
        ("casual", ongoing("deg.main", 4), casual, Some(pers), 0.5),
        ("one-off", one_off(), one_off_coefs, None, 0.0),
    ];
    let stop = StopControl::Tergm(TergmControl {
        min_proposals: 1_000,
        max_proposals: 30_000,
        pval: 0.2,
        add: 1.0,
    });
    let mut got = Vec::new();
    for (k, (name, spec, mut form, pers, df)) in networks.into_iter().enumerate() {
        let specs: Vec<&ModelSpec> = std::iter::once(&spec)
            .chain(pers.as_ref().map(|_| &agemix))
            .collect();
        let mut pop = Population::new(2_000, 100 + k as u64);
        let control = Control {
            stop,
            discordance_fraction: df,
            mode: Mode::Chain,
        };
        let persistence = pers.as_deref().map(|p| (&agemix, p));
        let mut model = CompiledStergm::new(
            (&spec, &form),
            persistence,
            pop.n(),
            pop.columns(&specs, 0),
            [],
            control,
        )
        .unwrap();
        let mut rng = Rng::seed_from_u64(1_000 + k as u64);
        let mut h = Digest(0xcbf2_9ce4_8422_2325);
        for t in 0..24 {
            if t > 0 && t % 4 == 0 {
                let ids = pop.churn(5, 7);
                model.delete_nodes(&ids).unwrap();
                let new = pop.columns(&specs, pop.n() as usize - 7);
                model.add_nodes(7, new).unwrap();
            }
            form[0] += 0.01 * (f64::from(t % 5) - 2.0);
            model.set_coefs(&form, pers.as_deref()).unwrap();
            h.word(model.step(&mut rng).unwrap().into());
            h.edges(&model);
        }
        got.push((name, model.network().n_edges(), h.0));
    }
    assert_eq!(got, expected, "(network, edges, digest) = {got:?}");
}

/// A small model with a numeric attribute: `~ edges + nodefactor("race") +
/// absdiff("age")`.
fn small() -> (ModelSpec, Columns) {
    let spec = ModelSpec::new(
        vec![
            AttrSpec::categorical("race", &["B", "H", "W"]),
            AttrSpec::numeric("age"),
        ],
        vec![
            TermSpec::Edges,
            nodefactor("race"),
            TermSpec::AbsDiff {
                attr: "age".to_owned(),
                pow: 1.0,
            },
        ],
    );
    let columns = vec![
        (
            "race".to_owned(),
            AttrColumn::Codes((0..50).map(|v| v % 3).collect()),
        ),
        (
            "age".to_owned(),
            AttrColumn::Values((0..50).map(|v| 20.0 + f64::from(v)).collect()),
        ),
    ];
    (spec, columns)
}

const SMALL: [f64; 5] = [-3.0, 0.0, 0.2, -0.1, -0.05];

#[test]
fn controls_must_fit_the_model() {
    let (spec, columns) = small();
    let pers = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let new = |persistence: bool, control: Control| {
        let p = persistence.then_some((&pers, &[2.0][..]));
        CompiledStergm::new((&spec, &SMALL), p, 50, columns.clone(), [], control)
    };
    let mode = |mode: Mode| Control {
        mode,
        ..Control::default()
    };
    assert!(new(true, mode(Mode::Separable)).is_ok());
    assert!(matches!(
        new(false, mode(Mode::Separable)),
        Err(Error::Unsupported(_))
    ));
    assert!(new(false, mode(Mode::Exact(Draw::Thinning))).is_ok());
    assert!(matches!(
        new(true, mode(Mode::Exact(Draw::Thinning))),
        Err(Error::Unsupported(_))
    ));
    // absdiff reads a numeric attribute: no draw by types
    assert!(matches!(
        new(false, mode(Mode::Exact(Draw::Types))),
        Err(Error::NumericAttributes)
    ));
    let bad = [
        Control {
            discordance_fraction: 1.0,
            ..Control::default()
        },
        Control {
            stop: StopControl::PerNode(0.0),
            ..Control::default()
        },
        Control {
            stop: StopControl::Fixed(0),
            ..Control::default()
        },
    ];
    for control in bad {
        assert!(
            matches!(new(true, control), Err(Error::InvalidControl(_))),
            "{control:?}"
        );
    }
    // a control that does not fit leaves the model as it was
    let mut model = new(true, Control::default()).unwrap();
    assert!(
        model
            .set_control(mode(Mode::Exact(Draw::Thinning)))
            .is_err()
    );
    assert_eq!(model.control(), Control::default());
    let per_node = Control {
        stop: StopControl::PerNode(2.0),
        ..Control::default()
    };
    model.set_control(per_node).unwrap();
    assert_eq!(model.step(&mut Rng::seed_from_u64(1)).unwrap(), 100);
}

#[test]
fn inputs_are_checked() {
    let (spec, columns) = small();
    let new = |columns: Columns, edges: Vec<Dyad>| {
        CompiledStergm::new(
            (&spec, &SMALL),
            None,
            50,
            columns,
            edges,
            Control::default(),
        )
    };
    assert!(matches!(
        new(columns.clone(), vec![Dyad::new(0, 1), Dyad::new(1, 0)]),
        Err(Error::DuplicateEdge(_))
    ));
    assert!(matches!(
        new(columns.clone(), vec![Dyad::new(0, 50)]),
        Err(Error::InvalidNode(50))
    ));
    assert!(matches!(
        new(columns[..1].to_vec(), Vec::new()),
        Err(Error::MissingAttribute(_))
    ));
    let mut extra = columns.clone();
    extra.push(("sex".to_owned(), AttrColumn::Codes(vec![0; 50])));
    assert!(matches!(
        new(extra, Vec::new()),
        Err(Error::UnknownAttribute(_))
    ));
    let short = vec![
        columns[0].clone(),
        ("age".to_owned(), AttrColumn::Values(vec![1.0; 49])),
    ];
    assert!(matches!(
        new(short, Vec::new()),
        Err(Error::AttributeLength { .. })
    ));
    let wrong = CompiledStergm::new(
        (&spec, &SMALL[..4]),
        None,
        50,
        columns.clone(),
        [],
        Control::default(),
    );
    assert!(matches!(wrong, Err(Error::CoefLength { .. })));

    let mut model = new(columns, vec![Dyad::new(0, 1)]).unwrap();
    assert!(model.set_codes("race", vec![3; 50]).is_err());
    assert!(model.set_values("race", vec![0.0; 50]).is_err());
    let arrivals = vec![
        ("age".to_owned(), AttrColumn::Values(vec![30.0, 31.0])),
        ("race".to_owned(), AttrColumn::Codes(vec![0, 2])),
    ];
    model.add_nodes(2, arrivals.clone()).unwrap();
    assert_eq!(model.n_nodes(), 52);
    assert!(matches!(
        model.add_nodes(2, arrivals[..1].to_vec()),
        Err(Error::MissingAttribute(_))
    ));
    assert!(matches!(
        model.rebuild(&[0], 0, Vec::new(), [Dyad::new(0, 51)]),
        Err(Error::InvalidNode(51))
    ));
    assert_eq!(model.n_nodes(), 52);
    model
        .rebuild(&[0], 0, Vec::new(), [Dyad::new(0, 50)])
        .unwrap();
    assert_eq!((model.n_nodes(), model.network().n_edges()), (51, 1));
}

/// The exact draw replaces the network at every step, across population
/// changes, with either method.
#[test]
fn exact_draws_follow_the_population() {
    let spec = ModelSpec::new(
        vec![categorical("race")],
        vec![TermSpec::Edges, nodematch("race", false)],
    );
    for draw in [Draw::Thinning, Draw::Types] {
        let control = Control {
            mode: Mode::Exact(draw),
            ..Control::default()
        };
        let codes = AttrColumn::Codes((0..400).map(|v| v % 3).collect());
        let mut model = CompiledStergm::new(
            (&spec, &[-5.0, 1.0]),
            None,
            400,
            vec![("race".to_owned(), codes)],
            [],
            control,
        )
        .unwrap();
        let mut rng = Rng::seed_from_u64(2);
        let mut previous = Vec::new();
        for t in 0..6 {
            if t == 3 {
                model.delete_nodes(&[0, 1, 2]).unwrap();
                model
                    .add_nodes(
                        10,
                        vec![("race".to_owned(), AttrColumn::Codes(vec![1; 10]))],
                    )
                    .unwrap();
            }
            assert_eq!(model.step(&mut rng).unwrap(), 0);
            let edges = model.network().edges().to_vec();
            // about 400^2 / 2 * (logistic(-4) / 3 + 2 logistic(-5) / 3) = 840 edges, a fresh draw each time
            assert!((650..1050).contains(&edges.len()), "{} edges", edges.len());
            assert_ne!(edges, previous);
            previous = edges;
        }
        assert_eq!(model.n_nodes(), 407);
    }
}

/// A population needs a dyad: fewer than 2 nodes are refused when a model is
/// compiled and when departures would leave fewer, and the model is unchanged.
#[test]
fn fewer_than_two_nodes_are_refused() {
    let spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let new = |n: u32| {
        CompiledStergm::new(
            (&spec, &[-2.0]),
            None,
            n,
            Vec::new(),
            [],
            Control::default(),
        )
    };
    assert!(matches!(new(0), Err(Error::TooFewNodes(0))));
    assert!(matches!(new(1), Err(Error::TooFewNodes(1))));
    let mut model = new(3).unwrap();
    assert!(matches!(
        model.delete_nodes(&[0, 2]),
        Err(Error::TooFewNodes(1))
    ));
    assert!(matches!(
        model.rebuild(&[0, 1, 2], 1, Vec::new(), []),
        Err(Error::TooFewNodes(1))
    ));
    assert_eq!(model.n_nodes(), 3);
    model.delete_nodes(&[1]).unwrap();
    assert_eq!(model.n_nodes(), 2);
    model.step(&mut Rng::seed_from_u64(1)).unwrap();
}

/// A draw by thinning whose rate of candidates overflows (coefficients too
/// large for the nodes, after `set_coefs`) is an error from `step`, with the
/// network as it was: an exact draw, and a separable step's formation.
#[test]
fn an_overflowing_draw_fails_and_keeps_the_network() {
    let spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    for separable in [false, true] {
        let control = Control {
            mode: if separable {
                Mode::Separable
            } else {
                Mode::Exact(Draw::Thinning)
            },
            ..Control::default()
        };
        let persistence = separable.then_some((&edges, &[3.0][..]));
        let mut model =
            CompiledStergm::new((&spec, &[-3.0]), persistence, 50, Vec::new(), [], control)
                .unwrap();
        let mut rng = Rng::seed_from_u64(1);
        model.step(&mut rng).unwrap();
        let before = model.network().edges().to_vec();
        assert!(!before.is_empty());
        // exp(800) overflows
        model
            .set_coefs(&[800.0], separable.then_some(&[3.0][..]))
            .unwrap();
        assert!(matches!(model.step(&mut rng), Err(Error::Unsupported(_))));
        assert_eq!(
            model.network().edges(),
            &before[..],
            "separable {separable}"
        );
    }
}

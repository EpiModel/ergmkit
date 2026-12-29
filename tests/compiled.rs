//! The compiled model through the public API: an EpiModel HIV model's three
//! networks, specified as data, give the recorded reference chains (the
//! digests of the crate's internal golden test `steps`); and what a compiled
//! model refuses.

use ergmkit::{
    AttributeColumn, AttributeSpec, Columns, CompiledStergm, Control, Draw, Dyad, Error,
    ModelInput, ModelSpec, Network, Sampler, StopControl, TergmControl, TermSpec,
};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

const LEVELS: [(&str, u32); 7] = [
    ("age.grp", 5),
    ("race", 3),
    ("deg.casl", 4),
    ("deg.main", 3),
    ("role.class", 3),
    ("risk.grp", 5),
    ("deg.tot", 4),
];

/// The edges of `network` between nodes other than `deleted`, in its order,
/// renumbered as EpiModel's `delete_vertices()` does: node k becomes
/// k - #{deleted nodes < k}.
fn surviving_edges(network: &Network, deleted: &[u32]) -> Vec<Dyad> {
    let mut new_id: Vec<Option<u32>> = vec![None; network.n_nodes() as usize];
    let mut next = 0;
    for (v, id) in new_id.iter_mut().enumerate() {
        if !deleted.contains(&(v as u32)) {
            *id = Some(next);
            next += 1;
        }
    }
    network
        .edges()
        .iter()
        .filter_map(|d| {
            Some(Dyad::new(
                new_id[d.low() as usize]?,
                new_id[d.high() as usize]?,
            ))
        })
        .collect()
}

fn categorical(name: &str) -> AttributeSpec {
    let k = LEVELS.iter().find(|(n, _)| *n == name).unwrap().1;
    AttributeSpec {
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
    rng: Xoshiro256StarStar,
}

impl Population {
    fn new(n: u32, seed: u64) -> Self {
        let mut rng = Xoshiro256StarStar::seed_from_u64(seed);
        let codes = LEVELS
            .iter()
            .map(|&(_, l)| (0..n).map(|_| rng.random_range(0..l)).collect())
            .collect();
        Self { codes, rng }
    }

    fn n(&self) -> u32 {
        self.codes[0].len() as u32
    }

    /// The columns of the attributes `specs` read.
    fn columns(&self, specs: &[&ModelSpec]) -> Columns {
        let read = |name: &str| {
            specs
                .iter()
                .any(|s| s.attributes.iter().any(|a| a.name == name))
        };
        LEVELS
            .iter()
            .zip(&self.codes)
            .filter(|((name, _), _)| read(name))
            .map(|(&(name, _), codes)| (name.to_owned(), AttributeColumn::Codes(codes.clone())))
            .collect()
    }

    /// Deletes `n_deleted` distinct nodes and adds `n_add`; returns the deleted ids.
    fn churn(&mut self, n_deleted: u32, n_add: u32) -> Vec<u32> {
        let mut ids = Vec::new();
        while ids.len() < n_deleted as usize {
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

fn ongoing_coefs(n_stats: usize, degree_levels: usize, rng: &mut Xoshiro256StarStar) -> Vec<f64> {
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
/// steps and nodes deleted and added every 4 steps (the population replaced):
/// the digests the internal golden test records for the same models built
/// term by term. The digests are recorded on Linux x86-64 (see
/// `src/tests/golden.rs`).
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_arch = "x86_64")),
    ignore = "digests are recorded on Linux x86-64; other platforms may differ in the last bits"
)]
fn specs_give_the_reference_chains() {
    let expected = [
        ("main", 1151, 9_969_091_448_756_764_238),
        ("casual", 1812, 12_560_180_262_947_479_940),
        ("one-off", 170, 1_595_691_536_577_243_520),
    ];
    let mut rng = Xoshiro256StarStar::seed_from_u64(7);
    let persistence_coefs: Vec<f64> = (0..6)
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
            Some(persistence_coefs.clone()),
            0.5,
        ),
        (
            "casual",
            ongoing("deg.main", 4),
            casual,
            Some(persistence_coefs),
            0.5,
        ),
        ("one-off", one_off(), one_off_coefs, None, 0.0),
    ];
    let stop = StopControl::Tergm(TergmControl {
        min_proposals: 1_000,
        max_proposals: 30_000,
        pval: 0.2,
        add: 1.0,
    });
    let mut got = Vec::new();
    for (k, (name, spec, mut formation_coefs, persistence_coefs, discordance_fraction)) in
        networks.into_iter().enumerate()
    {
        let specs: Vec<&ModelSpec> = std::iter::once(&spec)
            .chain(persistence_coefs.as_ref().map(|_| &agemix))
            .collect();
        let mut pop = Population::new(2_000, 100 + k as u64);
        let control = Control {
            stop,
            discordance_fraction,
            sampler: Sampler::Chain,
        };
        let persistence = persistence_coefs
            .as_deref()
            .map(|p| ModelInput::new(&agemix, p));
        let mut model = CompiledStergm::new(
            ModelInput::new(&spec, &formation_coefs),
            persistence,
            pop.n(),
            pop.columns(&specs),
            [],
            control,
        )
        .unwrap();
        let mut rng = Xoshiro256StarStar::seed_from_u64(1_000 + k as u64);
        let mut h = Digest(0xcbf2_9ce4_8422_2325);
        for t in 0..24 {
            if t > 0 && t % 4 == 0 {
                let ids = pop.churn(5, 7);
                let edges = surviving_edges(model.network(), &ids);
                model
                    .replace_population(pop.n(), pop.columns(&specs), edges)
                    .unwrap();
            }
            formation_coefs[0] += 0.01 * (f64::from(t % 5) - 2.0);
            model
                .set_coefs(&formation_coefs, persistence_coefs.as_deref())
                .unwrap();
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
            AttributeSpec::categorical("race", &["B", "H", "W"]),
            AttributeSpec::numeric("age"),
        ],
        vec![
            TermSpec::Edges,
            nodefactor("race"),
            TermSpec::absdiff("age", 1.0),
        ],
    );
    let columns = vec![
        (
            "race".to_owned(),
            AttributeColumn::Codes((0..50).map(|v| v % 3).collect()),
        ),
        (
            "age".to_owned(),
            AttributeColumn::Values((0..50).map(|v| 20.0 + f64::from(v)).collect()),
        ),
    ];
    (spec, columns)
}

const SMALL: [f64; 5] = [-3.0, 0.0, 0.2, -0.1, -0.05];

#[test]
fn controls_must_fit_the_model() {
    let (spec, columns) = small();
    let persistence_spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let new = |persistence: bool, control: Control| {
        let p = persistence.then_some(ModelInput::new(&persistence_spec, &[2.0][..]));
        CompiledStergm::new(
            ModelInput::new(&spec, &SMALL),
            p,
            50,
            columns.clone(),
            [],
            control,
        )
    };
    let with_sampler = |sampler: Sampler| Control {
        sampler,
        ..Control::default()
    };
    assert!(new(true, with_sampler(Sampler::Separable)).is_ok());
    assert!(matches!(
        new(false, with_sampler(Sampler::Separable)),
        Err(Error::Unsupported(_))
    ));
    assert!(new(false, with_sampler(Sampler::Exact(Draw::Thinning))).is_ok());
    assert!(matches!(
        new(true, with_sampler(Sampler::Exact(Draw::Thinning))),
        Err(Error::Unsupported(_))
    ));
    // absdiff reads a numeric attribute: no draw by types
    assert!(matches!(
        new(false, with_sampler(Sampler::Exact(Draw::Types))),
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
            .set_control(with_sampler(Sampler::Exact(Draw::Thinning)))
            .is_err()
    );
    assert_eq!(model.control(), Control::default());
    let per_node = Control {
        stop: StopControl::PerNode(2.0),
        ..Control::default()
    };
    model.set_control(per_node).unwrap();
    assert_eq!(
        model
            .step(&mut Xoshiro256StarStar::seed_from_u64(1))
            .unwrap(),
        100
    );
}

/// A draw by types needs the levels of the attributes the model reads to make
/// at most 2048 combinations: more are refused when the model is compiled and
/// by `set_control`, whichever codes the nodes have.
#[test]
fn a_draw_by_types_takes_at_most_2048_combinations_of_levels() {
    let new = |levels_b: u32, draw: Draw| {
        let levels = |k: u32| (0..k).map(|l| l.to_string()).collect::<Vec<_>>();
        let spec = ModelSpec::new(
            vec![
                AttributeSpec::categorical("a", &levels(32)),
                AttributeSpec::categorical("b", &levels(levels_b)),
            ],
            vec![
                TermSpec::Edges,
                nodematch("a", false),
                nodematch("b", false),
            ],
        );
        let columns = vec![
            ("a".to_owned(), AttributeColumn::Codes(vec![0, 1, 0, 1])),
            ("b".to_owned(), AttributeColumn::Codes(vec![0, 0, 1, 1])),
        ];
        let control = Control {
            sampler: Sampler::Exact(draw),
            ..Control::default()
        };
        CompiledStergm::new(
            ModelInput::new(&spec, &[-1.0, 0.5, 0.5]),
            None,
            4,
            columns,
            [],
            control,
        )
    };
    // 2048 codes: the largest hazard tables
    let mut largest = new(64, Draw::Types).unwrap();
    assert_eq!(
        largest
            .step(&mut Xoshiro256StarStar::seed_from_u64(1))
            .unwrap(),
        0
    );
    assert!(matches!(new(65, Draw::Types), Err(Error::Unsupported(_))));
    let mut model = new(65, Draw::Thinning).unwrap();
    let types = Control {
        sampler: Sampler::Exact(Draw::Types),
        ..model.control()
    };
    assert!(matches!(
        model.set_control(types),
        Err(Error::Unsupported(_))
    ));
    assert_eq!(model.control().sampler, Sampler::Exact(Draw::Thinning));
}

#[test]
fn inputs_are_checked() {
    let (spec, columns) = small();
    let new = |columns: Columns, edges: Vec<Dyad>| {
        CompiledStergm::new(
            ModelInput::new(&spec, &SMALL),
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
    extra.push(("sex".to_owned(), AttributeColumn::Codes(vec![0; 50])));
    assert!(matches!(
        new(extra, Vec::new()),
        Err(Error::UnknownAttribute(_))
    ));
    let short = vec![
        columns[0].clone(),
        ("age".to_owned(), AttributeColumn::Values(vec![1.0; 49])),
    ];
    assert!(matches!(
        new(short, Vec::new()),
        Err(Error::AttributeLength { .. })
    ));
    let wrong = CompiledStergm::new(
        ModelInput::new(&spec, &SMALL[..4]),
        None,
        50,
        columns.clone(),
        [],
        Control::default(),
    );
    assert!(matches!(wrong, Err(Error::CoefLength { .. })));
    let mut not_a_number = SMALL;
    not_a_number[1] = f64::NAN;
    let e = CompiledStergm::new(
        ModelInput::new(&spec, &not_a_number),
        None,
        50,
        columns.clone(),
        [],
        Control::default(),
    )
    .unwrap_err();
    assert!(matches!(e, Error::InvalidCoef { index: 1, value } if value.is_nan()));
    assert!(
        e.to_string()
            .starts_with("coefficient at index 1 (0 is first) is NaN"),
        "{e}"
    );

    let mut twice = columns.clone();
    twice.push(columns[1].clone());
    assert_eq!(
        new(twice, Vec::new()).unwrap_err(),
        Error::DuplicateAttribute("age".to_owned())
    );
    let kind = vec![
        columns[0].clone(),
        ("age".to_owned(), AttributeColumn::Codes(vec![30; 50])),
    ];
    let e = new(kind, Vec::new()).unwrap_err();
    assert_eq!(
        e,
        Error::AttributeKind {
            name: "age".to_owned(),
            expected: "values"
        }
    );
    assert_eq!(e.to_string(), "attribute `age`: expected values");
    let short = vec![
        columns[0].clone(),
        ("age".to_owned(), AttributeColumn::Values(vec![30.0])),
    ];
    let e = new(short, Vec::new()).unwrap_err();
    assert_eq!(e.to_string(), "attribute `age`: 1 values for 50 nodes");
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
            sampler: Sampler::Exact(draw),
            ..Control::default()
        };
        let codes = AttributeColumn::Codes((0..400).map(|v| v % 3).collect());
        let mut model = CompiledStergm::new(
            ModelInput::new(&spec, &[-5.0, 1.0]),
            None,
            400,
            vec![("race".to_owned(), codes)],
            [],
            control,
        )
        .unwrap();
        let mut rng = Xoshiro256StarStar::seed_from_u64(2);
        let mut previous = Vec::new();
        for t in 0..6 {
            if t == 3 {
                // 3 nodes gone, 10 more of the second race
                let codes = (3..400).map(|v| v % 3).chain([1; 10]).collect();
                model
                    .replace_population(
                        407,
                        vec![("race".to_owned(), AttributeColumn::Codes(codes))],
                        [],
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
/// compiled and when its population is replaced, and the model is unchanged.
#[test]
fn fewer_than_two_nodes_are_refused() {
    let spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let new = |n: u32| {
        CompiledStergm::new(
            ModelInput::new(&spec, &[-2.0]),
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
        model.replace_population(1, Vec::new(), []),
        Err(Error::TooFewNodes(1))
    ));
    assert_eq!(model.n_nodes(), 3);
    model.replace_population(2, Vec::new(), []).unwrap();
    assert_eq!(model.n_nodes(), 2);
    model
        .step(&mut Xoshiro256StarStar::seed_from_u64(1))
        .unwrap();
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
            sampler: if separable {
                Sampler::Separable
            } else {
                Sampler::Exact(Draw::Thinning)
            },
            ..Control::default()
        };
        let persistence = separable.then_some(ModelInput::new(&edges, &[3.0][..]));
        let mut model = CompiledStergm::new(
            ModelInput::new(&spec, &[-3.0]),
            persistence,
            50,
            Vec::new(),
            [],
            control,
        )
        .unwrap();
        let mut rng = Xoshiro256StarStar::seed_from_u64(1);
        model.step(&mut rng).unwrap();
        let before = model.network().edges().to_vec();
        assert_ne!(before, [] as [Dyad; 0]);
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

/// A large intercept that cancels large nodal values, either way, is drawn at
/// the dyads' probability, 1/2 here, by thinning and by a separable step's
/// formation.
#[test]
fn a_cancelling_intercept_is_drawn_at_its_probability() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x")],
        vec![TermSpec::Edges, TermSpec::nodecov("x")],
    );
    let edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    for separable in [false, true] {
        for coefs in [[1600.0, -800.0], [-1600.0, 800.0]] {
            let control = Control {
                sampler: if separable {
                    Sampler::Separable
                } else {
                    Sampler::Exact(Draw::Thinning)
                },
                ..Control::default()
            };
            let mut model = CompiledStergm::new(
                ModelInput::new(&spec, &coefs),
                separable.then_some(ModelInput::new(&edges, &[0.0][..])),
                32,
                vec![("x".to_owned(), AttributeColumn::Values(vec![1.0; 32]))],
                [],
                control,
            )
            .unwrap();
            model
                .step(&mut Xoshiro256StarStar::seed_from_u64(3))
                .unwrap();
            // Binomial(496, 1/2): 248 edges, sd about 11
            let n_edges = model.network().n_edges();
            assert!(
                (193..=303).contains(&n_edges),
                "{n_edges} edges, separable {separable}, coefs {coefs:?}"
            );
        }
    }
}

/// A matching term beside a cancelling intercept keeps its share of the bound:
/// `edges + nodecov(x) + nodematch(group)` with every dyad at eta 4 is drawn at
/// logistic(4) when the coefficients' rounding is small, and refused, with the
/// network as it was, when it could exceed the bound (coefficients near 1e18).
#[test]
fn a_bound_beside_a_cancelling_intercept_is_kept() {
    let spec = ModelSpec::new(
        vec![
            AttributeSpec::numeric("x"),
            AttributeSpec::categorical("group", &["A", "B"]),
        ],
        vec![
            TermSpec::Edges,
            TermSpec::nodecov("x"),
            TermSpec::nodematch("group"),
        ],
    );
    let control = Control {
        sampler: Sampler::Exact(Draw::Thinning),
        ..Control::default()
    };
    let start = [Dyad::new(0, 1)];
    let compile = |coefs: &[f64]| {
        CompiledStergm::new(
            ModelInput::new(&spec, coefs),
            None,
            100,
            vec![
                ("x".to_owned(), AttributeColumn::Values(vec![1.0; 100])),
                ("group".to_owned(), AttributeColumn::Codes(vec![0; 100])),
            ],
            start,
            control,
        )
        .unwrap()
    };
    let mut rng = Xoshiro256StarStar::seed_from_u64(7);
    let mut moderate = compile(&[-2000.0, 1000.0, 4.0]);
    moderate.step(&mut rng).unwrap();
    // Binomial(4950, logistic(4)): about 4861 edges, sd about 9.3
    let n_edges = moderate.network().n_edges();
    assert!((4814..=4908).contains(&n_edges), "{n_edges} edges");
    let mut extreme = compile(&[-2e18, 1e18, 4.0]);
    assert!(matches!(extreme.step(&mut rng), Err(Error::Unsupported(_))));
    assert_eq!(extreme.network().edges(), &start[..]);
}

/// A thinning model on 32 nodes with `columns`, on the network `(0, 1)`.
fn compile_thinning(
    spec: &ModelSpec,
    coefs: &[f64],
    columns: Columns,
) -> Result<CompiledStergm, Error> {
    let control = Control {
        sampler: Sampler::Exact(Draw::Thinning),
        ..Control::default()
    };
    CompiledStergm::new(
        ModelInput::new(spec, coefs),
        None,
        32,
        columns,
        [Dyad::new(0, 1)],
        control,
    )
}

/// A step of [`compile_thinning`]'s model: its result, and the network after it.
fn thinning_step(
    spec: &ModelSpec,
    coefs: &[f64],
    columns: Columns,
) -> (Result<u32, Error>, Vec<Dyad>) {
    let mut model = compile_thinning(spec, coefs, columns).unwrap();
    let result = model.step(&mut Xoshiro256StarStar::seed_from_u64(5));
    (result, model.network().edges().to_vec())
}

/// Nodal values that overflow (1e308 times 4 minus 1e308 times 4) are refused
/// by `new`; nodal values that are all -Inf empty the network.
#[test]
fn an_overflowing_nodal_value_is_refused_not_read_as_minus_infinity() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x"), AttributeSpec::numeric("y")],
        vec![TermSpec::nodecov("x"), TermSpec::nodecov("y")],
    );
    let columns = || -> Columns {
        vec![
            ("x".to_owned(), AttributeColumn::Values(vec![1e308; 32])),
            ("y".to_owned(), AttributeColumn::Values(vec![1e308; 32])),
        ]
    };
    let refused = compile_thinning(&spec, &[4.0, -4.0], columns());
    assert_eq!(refused.unwrap_err(), Error::PredictorOverflow);
    let (drawn, network) = thinning_step(&spec, &[f64::NEG_INFINITY, 0.0], columns());
    assert!(drawn.is_ok() && network.is_empty());
}

/// A numeric term with coefficient 0 plays no part, however large its
/// statistic: `absdiff(x, pow = 2)` at 0 with x in {0, 1e200} draws the same
/// edges, seed for seed, as with x in {0, 1}. With a nonzero coefficient, the
/// overflow is refused by `new`, whatever the sign.
#[test]
fn a_numeric_term_is_skipped_at_zero_and_refused_when_it_overflows() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x")],
        vec![TermSpec::absdiff("x", 2.0)],
    );
    let x = |high: f64| -> Columns {
        let values = (0..32)
            .map(|v| if v % 2 == 0 { 0.0 } else { high })
            .collect();
        vec![("x".to_owned(), AttributeColumn::Values(values))]
    };
    let (drawn, harmless) = thinning_step(&spec, &[0.0], x(1.0));
    drawn.unwrap();
    let (drawn, large) = thinning_step(&spec, &[0.0], x(1e200));
    drawn.unwrap();
    assert_eq!(large, harmless);
    for coef in [-1.0, 1.0] {
        let refused = compile_thinning(&spec, &[coef], x(1e200));
        assert_eq!(
            refused.unwrap_err(),
            Error::PredictorOverflow,
            "coefficient {coef}"
        );
    }
    // a constant column of large values has no difference to overflow
    let constant = vec![("x".to_owned(), AttributeColumn::Values(vec![1e200; 32]))];
    assert!(thinning_step(&spec, &[-1.0], constant).0.is_ok());

    // nodecov at 1e308 draws as at 0 on a column of 0, and draws on 1e-308
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x")],
        vec![TermSpec::nodecov("x")],
    );
    let column = |value: f64| -> Columns {
        vec![("x".to_owned(), AttributeColumn::Values(vec![value; 32]))]
    };
    let (drawn, at_zero) = thinning_step(&spec, &[0.0], column(0.0));
    drawn.unwrap();
    let (drawn, large) = thinning_step(&spec, &[1e308], column(0.0));
    drawn.unwrap();
    assert_eq!(large, at_zero);
    assert!(thinning_step(&spec, &[1e308], column(1e-308)).0.is_ok());
}

/// A node whose relative weight `exp(a_i - max a)` would be subnormal is
/// refused with the network as it was: `nodecov(x)` at -708.5 on x in {0, 1}.
/// At -708 the weight is normal and the draw is made.
#[test]
fn a_subnormal_node_weight_is_refused() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x")],
        vec![TermSpec::nodecov("x")],
    );
    let x = || -> Columns {
        let values = (0..32).map(|v| f64::from(v % 2)).collect();
        vec![("x".to_owned(), AttributeColumn::Values(values))]
    };
    let (refused, network) = thinning_step(&spec, &[-708.5], x());
    assert!(matches!(refused, Err(Error::Unsupported(_))));
    assert_eq!(network, [Dyad::new(0, 1)]);
    assert!(thinning_step(&spec, &[-708.0], x()).0.is_ok());
}

/// A very negative table cell, which cannot raise the bound, does not widen
/// it: `nodemix(group)` at `[0, 0, -1e18]` with every node in group A is drawn
/// at probability 1/2.
#[test]
fn a_very_negative_table_cell_does_not_widen_the_bound() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::categorical("group", &["A", "B"])],
        vec![TermSpec::nodemix("group")],
    );
    let group = vec![("group".to_owned(), AttributeColumn::Codes(vec![0; 32]))];
    let (drawn, edges) = thinning_step(&spec, &[0.0, 0.0, -1e18], group);
    drawn.unwrap();
    // Binomial(496, 1/2): 248 edges, sd about 11
    assert!((193..=303).contains(&edges.len()), "{} edges", edges.len());
}

/// Nodal values too far apart for every node's weight to be represented are
/// refused by thinning, with the network as it was, rather than leaving the
/// nodes of weight 0 without edges.
#[test]
fn an_unrepresentable_thinning_draw_fails_and_keeps_the_network() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x")],
        vec![TermSpec::Edges, TermSpec::nodecov("x")],
    );
    let control = Control {
        sampler: Sampler::Exact(Draw::Thinning),
        ..Control::default()
    };
    let x = AttributeColumn::Values((0..32).map(|v| f64::from(v % 2)).collect());
    let mut model = CompiledStergm::new(
        ModelInput::new(&spec, &[-1.0, 0.0]),
        None,
        32,
        vec![("x".to_owned(), x)],
        [],
        control,
    )
    .unwrap();
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    model.step(&mut rng).unwrap();
    let before = model.network().edges().to_vec();
    assert_ne!(before, [] as [Dyad; 0]);
    // the nodes of x = 1 have a weight of exp(-800) relative to the others
    model.set_coefs(&[-1.0, -800.0], None).unwrap();
    assert!(matches!(model.step(&mut rng), Err(Error::Unsupported(_))));
    assert_eq!(model.network().edges(), &before[..]);
}

/// A clone is an independent copy: stepped with the same seed, it gives the
/// original's network, and the original does not move with it.
#[test]
fn a_clone_steps_as_the_original() {
    let (spec, columns) = small();
    let persistence_spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let mut model = CompiledStergm::new(
        ModelInput::new(&spec, &SMALL[..]),
        Some(ModelInput::new(&persistence_spec, &[2.0])),
        50,
        columns,
        [Dyad::new(0, 1), Dyad::new(2, 3)],
        Control::default(),
    )
    .unwrap();
    model
        .step(&mut Xoshiro256StarStar::seed_from_u64(1))
        .unwrap();
    let start = model.network().edges().to_vec();
    let mut fork = model.clone();
    for _ in 0..3 {
        fork.step(&mut Xoshiro256StarStar::seed_from_u64(7))
            .unwrap();
    }
    assert_eq!(model.network().edges(), &start[..]);
    for _ in 0..3 {
        model
            .step(&mut Xoshiro256StarStar::seed_from_u64(7))
            .unwrap();
    }
    assert_ne!(model.network().edges(), &start[..]);
    assert_eq!(model.network().edges(), fork.network().edges());
}

/// A random population of `n_nodes` nodes for [`small`]'s spec, or for a
/// spec of `race` and `deg.tot` (`categorical_only`).
fn population(n_nodes: u32, categorical_only: bool, seed: u64) -> Columns {
    let mut rng = Xoshiro256StarStar::seed_from_u64(seed);
    let race = AttributeColumn::Codes((0..n_nodes).map(|_| rng.random_range(0..3)).collect());
    let other = if categorical_only {
        (
            "deg.tot".to_owned(),
            AttributeColumn::Codes((0..n_nodes).map(|_| rng.random_range(0..4)).collect()),
        )
    } else {
        (
            "age".to_owned(),
            AttributeColumn::Values(
                (0..n_nodes)
                    .map(|_| 20.0 + 50.0 * rng.random::<f64>())
                    .collect(),
            ),
        )
    };
    vec![("race".to_owned(), race), other]
}

/// A replaced population gives the model compiled on it, with every sampler:
/// the same draws from the same seed. The nodes come in another order and
/// number, and the coefficients change too, except for the draw by types,
/// which then draws from the hazards it kept.
#[test]
fn a_replaced_population_steps_as_a_fresh_compile() {
    // a table term too, so the node types are read
    let (mut table_spec, _) = small();
    table_spec.terms.push(nodematch("race", false));
    let categorical_spec = ModelSpec::new(
        vec![categorical("race"), categorical("deg.tot")],
        vec![
            TermSpec::Edges,
            nodematch("race", false),
            nodefactor("deg.tot"),
        ],
    );
    let persistence_spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let samplers = [
        Sampler::Chain,
        Sampler::Separable,
        Sampler::Exact(Draw::Thinning),
        Sampler::Exact(Draw::Types),
    ];
    for sampler in samplers {
        let categorical_only = sampler == Sampler::Exact(Draw::Types);
        let has_persistence = matches!(sampler, Sampler::Chain | Sampler::Separable);
        let (spec, mut coefs) = if categorical_only {
            (&categorical_spec, vec![-5.0, 0.8, 0.0, 0.2, 0.4, 0.6])
        } else {
            (&table_spec, [&SMALL[..], &[0.4]].concat())
        };
        let control = Control {
            stop: StopControl::PerNode(2.0),
            sampler,
            ..Control::default()
        };
        let new = |n_nodes: u32, columns: Columns, edges: Vec<Dyad>, coefs: &[f64]| {
            CompiledStergm::new(
                ModelInput::new(spec, coefs),
                has_persistence.then_some(ModelInput::new(&persistence_spec, &[2.0][..])),
                n_nodes,
                columns,
                edges,
                control,
            )
            .unwrap()
        };
        let mut replaced = new(
            200,
            population(200, categorical_only, 1),
            Vec::new(),
            &coefs,
        );
        let mut rng = Xoshiro256StarStar::seed_from_u64(2);
        for _ in 0..3 {
            replaced.step(&mut rng).unwrap();
        }
        // the old nodes in reverse order among 230
        let edges: Vec<Dyad> = replaced
            .network()
            .edges()
            .iter()
            .map(|d| Dyad::new(229 - d.low(), 229 - d.high()))
            .collect();
        assert!(!edges.is_empty(), "{sampler:?}");
        let columns = population(230, categorical_only, 3);
        // the draw by types keeps its hazards only with the same coefficients
        if !categorical_only {
            coefs[0] -= 0.2;
            coefs[1] += 0.1;
        }
        replaced
            .replace_population(230, columns.clone(), edges.clone())
            .unwrap();
        let persistence_coefs = has_persistence.then_some(&[2.0][..]);
        replaced.set_coefs(&coefs, persistence_coefs).unwrap();
        let mut fresh = new(230, columns, edges, &coefs);
        assert_eq!(replaced.network().edges(), fresh.network().edges());
        let (mut a, mut b) = (
            Xoshiro256StarStar::seed_from_u64(4),
            Xoshiro256StarStar::seed_from_u64(4),
        );
        for t in 0..3 {
            assert_eq!(
                replaced.step(&mut a).unwrap(),
                fresh.step(&mut b).unwrap(),
                "{sampler:?}, step {t}"
            );
            assert_eq!(
                replaced.network().edges(),
                fresh.network().edges(),
                "{sampler:?}, step {t}"
            );
        }
        assert!(replaced.network().n_edges() > 0, "{sampler:?}");
    }
}

/// A population refused by `replace_population` leaves the model as it was:
/// it steps as a copy that never saw it.
#[test]
fn a_refused_population_changes_nothing() {
    let (spec, columns) = small();
    let mut model = CompiledStergm::new(
        ModelInput::new(&spec, &SMALL),
        None,
        50,
        columns.clone(),
        [Dyad::new(0, 1)],
        Control::default(),
    )
    .unwrap();
    let untouched = model.clone();
    let with = |name: &str, column: AttributeColumn| -> Columns {
        columns
            .iter()
            .map(|(n, c)| {
                let c = if n == name { column.clone() } else { c.clone() };
                (n.clone(), c)
            })
            .collect()
    };
    let mut ages: Vec<f64> = (0..50).map(f64::from).collect();
    ages[7] = f64::NAN;
    let mut extra = columns.clone();
    extra.push(("sex".to_owned(), AttributeColumn::Codes(vec![0; 50])));
    let mut refuse = |columns: Columns, edges: Vec<Dyad>| {
        model.replace_population(50, columns, edges).unwrap_err()
    };
    assert!(matches!(
        refuse(
            with("race", AttributeColumn::Codes(vec![0; 49])),
            Vec::new()
        ),
        Error::AttributeLength { .. }
    ));
    assert!(matches!(
        refuse(
            with("race", AttributeColumn::Codes(vec![3; 50])),
            Vec::new()
        ),
        Error::CodeOutOfRange { .. }
    ));
    assert!(matches!(
        refuse(with("age", AttributeColumn::Values(ages)), Vec::new()),
        Error::NonFiniteValue { .. }
    ));
    assert!(matches!(
        refuse(columns[..1].to_vec(), Vec::new()),
        Error::MissingAttribute(_)
    ));
    assert!(matches!(
        refuse(extra, Vec::new()),
        Error::UnknownAttribute(_)
    ));
    assert!(matches!(
        refuse(columns.clone(), vec![Dyad::new(0, 1), Dyad::new(1, 0)]),
        Error::DuplicateEdge(_)
    ));
    assert!(matches!(
        refuse(columns.clone(), vec![Dyad::new(0, 50)]),
        Error::InvalidNode(50)
    ));
    assert!(matches!(
        model.replace_population(1, Vec::new(), []),
        Err(Error::TooFewNodes(1))
    ));
    assert_eq!((model.n_nodes(), model.network().n_edges()), (50, 1));
    let mut untouched = untouched;
    let (mut a, mut b) = (
        Xoshiro256StarStar::seed_from_u64(5),
        Xoshiro256StarStar::seed_from_u64(5),
    );
    for _ in 0..2 {
        assert_eq!(model.step(&mut a).unwrap(), untouched.step(&mut b).unwrap());
        assert_eq!(model.network().edges(), untouched.network().edges());
    }
}

/// Formation and persistence models of `spec`, with `coefs` in each, on the
/// values `x` of its numeric attribute `x`, if it has one.
fn compile_stergm(
    spec: &ModelSpec,
    coefs: [&[f64]; 2],
    x: &[f64],
) -> Result<CompiledStergm, Error> {
    let columns = spec
        .attributes
        .iter()
        .map(|a| (a.name.clone(), AttributeColumn::Values(x.to_vec())))
        .collect();
    CompiledStergm::new(
        ModelInput::new(spec, coefs[0]),
        Some(ModelInput::new(spec, coefs[1])),
        x.len() as u32,
        columns,
        [],
        Control::default(),
    )
}

/// An added edge lowers `isolates`: -Inf on it is refused in either model.
#[test]
fn minus_infinity_on_isolates_is_refused() {
    let spec = ModelSpec::new(Vec::new(), vec![TermSpec::Edges, TermSpec::Isolates]);
    let finite: &[f64] = &[0.0, -50.0];
    let infinite: &[f64] = &[0.0, f64::NEG_INFINITY];
    for coefs in [[infinite, finite], [finite, infinite]] {
        let e = compile_stergm(&spec, coefs, &[0.0; 4]).unwrap_err();
        assert_eq!(e, Error::StructuralZero { index: 1 });
        assert!(
            e.to_string()
                .starts_with("coefficient at index 1 (0 is first) is -Inf"),
            "{e}"
        );
    }
    compile_stergm(&spec, [finite, finite], &[0.0; 4]).unwrap();
}

/// -Inf on `nodecov` is refused when two nodes' values sum to less than 0.
#[test]
fn minus_infinity_on_nodecov_is_refused_for_a_negative_sum() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x")],
        vec![TermSpec::Edges, TermSpec::nodecov("x")],
    );
    let finite: &[f64] = &[0.0, -1.0];
    let infinite: &[f64] = &[0.0, f64::NEG_INFINITY];
    for coefs in [[infinite, finite], [finite, infinite]] {
        for x in [[-1.0, 0.5, 2.0], [2.0, 0.5, -1.0]] {
            assert_eq!(
                compile_stergm(&spec, coefs, &x).unwrap_err(),
                Error::StructuralZero { index: 1 },
                "{x:?}"
            );
        }
        for x in [[-1.0, 1.0, 2.0], [0.0, 0.0, 3.0]] {
            compile_stergm(&spec, coefs, &x).unwrap();
        }
    }
}

/// New values that make a -Inf `nodecov` coefficient invalid are refused by
/// `replace_population`, and the model steps as a copy that never saw them.
#[test]
fn a_population_that_invalidates_a_structural_zero_changes_nothing() {
    let spec = ModelSpec::new(
        vec![AttributeSpec::numeric("x")],
        vec![TermSpec::Edges, TermSpec::nodecov("x")],
    );
    let finite: &[f64] = &[1.0, -1.0];
    let infinite: &[f64] = &[1.0, f64::NEG_INFINITY];
    for coefs in [[infinite, finite], [finite, infinite]] {
        let mut model = compile_stergm(&spec, coefs, &[-1.0, 1.0, 2.0]).unwrap();
        let mut untouched = model.clone();
        let values = AttributeColumn::Values(vec![-1.0, 0.5, 2.0, 2.0]);
        let refused = model.replace_population(4, vec![("x".to_owned(), values)], []);
        assert_eq!(refused, Err(Error::StructuralZero { index: 1 }));
        assert_eq!(model.n_nodes(), 3);
        let (mut a, mut b) = (
            Xoshiro256StarStar::seed_from_u64(5),
            Xoshiro256StarStar::seed_from_u64(5),
        );
        for _ in 0..5 {
            assert_eq!(model.step(&mut a).unwrap(), untouched.step(&mut b).unwrap());
            assert_eq!(model.network().edges(), untouched.network().edges());
        }
    }
}

/// `nodecov(x) + nodecov(y)`: at coefficients 4 and -4 on values of 1e308, its
/// linear predictor overflows.
fn covariates() -> ModelSpec {
    ModelSpec::new(
        vec![AttributeSpec::numeric("x"), AttributeSpec::numeric("y")],
        vec![TermSpec::nodecov("x"), TermSpec::nodecov("y")],
    )
}

/// The columns of [`covariates`] on 30 nodes, every value `value`.
fn covariate_columns(value: f64) -> Columns {
    ["x", "y"]
        .map(|name| (name.to_owned(), AttributeColumn::Values(vec![value; 30])))
        .into()
}

/// A model on 30 nodes and a few edges, stepped by `sampler`.
fn compile_sampler(
    sampler: Sampler,
    formation: ModelInput<'_>,
    persistence: Option<ModelInput<'_>>,
    columns: Columns,
) -> Result<CompiledStergm, Error> {
    let control = Control {
        sampler,
        ..Control::default()
    };
    let edges = [Dyad::new(0, 1), Dyad::new(2, 3), Dyad::new(4, 5)];
    CompiledStergm::new(formation, persistence, 30, columns, edges, control)
}

/// `change` is refused as an overflow, and `model` then steps as a copy that
/// never saw it.
fn assert_overflow_changes_nothing(
    model: &mut CompiledStergm,
    change: impl FnOnce(&mut CompiledStergm) -> Result<(), Error>,
) {
    let mut untouched = model.clone();
    assert_eq!(change(model), Err(Error::PredictorOverflow));
    assert_eq!(model.n_nodes(), untouched.n_nodes());
    let (mut a, mut b) = (
        Xoshiro256StarStar::seed_from_u64(5),
        Xoshiro256StarStar::seed_from_u64(5),
    );
    for _ in 0..3 {
        assert_eq!(model.step(&mut a).unwrap(), untouched.step(&mut b).unwrap());
        assert_eq!(model.network().edges(), untouched.network().edges());
    }
}

/// Coefficients whose linear predictor overflows are refused by `new` and by
/// `set_coefs`, whatever the sampler.
#[test]
fn an_overflowing_predictor_is_refused_by_every_sampler() {
    let groups = ModelSpec::new(
        vec![AttributeSpec::categorical("group", &["A", "B", "C"])],
        vec![TermSpec::nodefactor("group")],
    );
    let group_column = || -> Columns {
        let codes = (0..30).map(|v| v % 3).collect();
        vec![("group".to_owned(), AttributeColumn::Codes(codes))]
    };
    let four_edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges; 4]);
    for (draw, spec, columns, large) in [
        (Draw::Types, &groups, group_column(), &[1e308, 0.0, 0.0][..]),
        (
            Draw::Thinning,
            &four_edges,
            Vec::new(),
            &[-1e308, -1e308, 1e308, 1e308],
        ),
    ] {
        let sampler = Sampler::Exact(draw);
        let refused = compile_sampler(sampler, ModelInput::new(spec, large), None, columns.clone());
        assert_eq!(refused.unwrap_err(), Error::PredictorOverflow, "{draw:?}");
        let zeros = vec![0.0; large.len()];
        let mut model =
            compile_sampler(sampler, ModelInput::new(spec, &zeros), None, columns).unwrap();
        assert_overflow_changes_nothing(&mut model, |m| m.set_coefs(large, None));
    }

    let covariates = covariates();
    let edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let (zeros, large): (&[f64], &[f64]) = (&[0.0, 0.0], &[4.0, -4.0]);
    let columns = covariate_columns(1e308);
    let chain = |coefs| {
        let formation = ModelInput::new(&covariates, coefs);
        compile_sampler(Sampler::Chain, formation, None, columns.clone())
    };
    assert_eq!(chain(large).unwrap_err(), Error::PredictorOverflow);
    assert_overflow_changes_nothing(&mut chain(zeros).unwrap(), |m| m.set_coefs(large, None));
    let separable = |coefs| {
        let formation = ModelInput::new(&edges, &[-3.0]);
        let persistence = Some(ModelInput::new(&covariates, coefs));
        compile_sampler(Sampler::Separable, formation, persistence, columns.clone())
    };
    assert_eq!(separable(large).unwrap_err(), Error::PredictorOverflow);
    assert_overflow_changes_nothing(&mut separable(zeros).unwrap(), |m| {
        m.set_coefs(&[-3.0], Some(large))
    });
}

/// Coefficients each accepted alone are refused when their magnitudes add to
/// too much: ten `edges` terms at 4e307, of both signs.
#[test]
fn coefficients_that_overflow_only_together_are_refused() {
    let edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges; 10]);
    let compile = |coefs: &[f64]| {
        let formation = ModelInput::new(&edges, coefs);
        compile_sampler(Sampler::Exact(Draw::Thinning), formation, None, Vec::new())
    };
    let together = [[-4e307; 5], [4e307; 5]].concat();
    for (k, &coef) in together.iter().enumerate() {
        let mut alone = [0.0; 10];
        alone[k] = coef;
        compile(&alone).unwrap();
    }
    assert_eq!(compile(&together).unwrap_err(), Error::PredictorOverflow);
}

/// `replace_population` refuses values on which the coefficients' linear
/// predictor overflows, and `set_coefs` checks on the values it accepted.
#[test]
fn an_overflowing_population_is_refused() {
    let covariates = covariates();
    let edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let (zeros, large): (&[f64], &[f64]) = (&[0.0, 0.0], &[4.0, -4.0]);
    for sampler in [Sampler::Chain, Sampler::Separable] {
        let separable = sampler == Sampler::Separable;
        let compile = |coefs| {
            let persistence = separable.then_some(ModelInput::new(&edges, &[1.0]));
            let formation = ModelInput::new(&covariates, coefs);
            compile_sampler(sampler, formation, persistence, covariate_columns(1.0)).unwrap()
        };
        let persistence = separable.then_some(&[1.0][..]);
        assert_overflow_changes_nothing(&mut compile(large), |m| {
            m.replace_population(30, covariate_columns(1e308), [])
        });
        let mut model = compile(zeros);
        model
            .replace_population(30, covariate_columns(1e308), [])
            .unwrap();
        assert_overflow_changes_nothing(&mut model, |m| m.set_coefs(large, persistence));
        model
            .replace_population(30, covariate_columns(1.0), [])
            .unwrap();
        model.set_coefs(large, persistence).unwrap();
    }
}

/// The traits a caller relies on: a model moves to another thread, an error
/// crosses one, and a dyad reads as its two nodes.
#[test]
fn common_traits() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<CompiledStergm>();
    assert_send_sync::<Error>();
    assert_send_sync::<ModelSpec>();

    let d = Dyad::new(5, 2);
    assert_eq!(d.to_string(), "(2, 5)");
    assert_eq!(<(u32, u32)>::from(d), (2, 5));
    assert_eq!(
        Error::DuplicateEdge(d).to_string(),
        "edge (2, 5) given twice"
    );
}

/// The controls as data: what they write reads back, a field left out takes its
/// default, an unknown one is an error.
#[cfg(feature = "serde")]
#[test]
fn controls_round_trip_as_json() {
    let stops = [
        StopControl::default(),
        StopControl::PerNode(2.5),
        StopControl::Fixed(5000),
    ];
    let every_sampler = [
        Sampler::Chain,
        Sampler::Separable,
        Sampler::Exact(Draw::Thinning),
        Sampler::Exact(Draw::Types),
    ];
    for stop in stops {
        for sampler in every_sampler {
            let control = Control {
                stop,
                discordance_fraction: 0.25,
                sampler,
            };
            let text = serde_json::to_string(&control).unwrap();
            let back: Control = serde_json::from_str(&text).unwrap();
            assert_eq!(back, control, "{text}");
        }
    }
    let control = Control {
        stop: StopControl::PerNode(2.0),
        sampler: Sampler::Exact(Draw::Types),
        ..Control::default()
    };
    assert_eq!(
        serde_json::to_string(&control).unwrap(),
        r#"{"stop":{"per_node":2.0},"discordance_fraction":0.5,"sampler":{"exact":"types"}}"#
    );
    let partial: Control =
        serde_json::from_str(r#"{"sampler": "separable", "stop": {"tergm": {"pval": 0.1}}}"#)
            .unwrap();
    let expected = Control {
        sampler: Sampler::Separable,
        stop: StopControl::Tergm(TergmControl {
            pval: 0.1,
            ..TergmControl::default()
        }),
        ..Control::default()
    };
    assert_eq!(partial, expected);
    assert_eq!(
        serde_json::from_str::<Control>("{}").unwrap(),
        Control::default()
    );
    for bad in [
        r#"{"sampler": "chain", "burnin": 3}"#,
        r#"{"sampler": "exact"}"#,
        r#"{"mode": "separable"}"#,
        r#"{"stop": {"tergm": {"pvalue": 0.1}}}"#,
    ] {
        assert!(serde_json::from_str::<Control>(bad).is_err(), "{bad}");
    }
}

/// The calibration's settings as data: what they write reads back, a field left
/// out takes its default, an unknown one is an error; a report writes.
#[cfg(feature = "serde")]
#[test]
fn calibration_settings_and_reports_as_json() {
    use ergmkit::Calibration;

    let calibration = Calibration {
        ladder: vec![0.5, 1.0],
        reference: 4.0,
        replicates: 20,
        ..Calibration::default()
    };
    let text = serde_json::to_string(&calibration).unwrap();
    assert_eq!(
        serde_json::from_str::<Calibration>(&text).unwrap(),
        calibration
    );
    assert_eq!(
        serde_json::from_str::<Calibration>(r#"{"replicates": 100}"#).unwrap(),
        Calibration {
            replicates: 100,
            ..Calibration::default()
        }
    );
    let refused = serde_json::from_str::<Calibration>(r#"{"candidates": [1]}"#).unwrap_err();
    assert!(
        refused.to_string().contains("unknown field `candidates`"),
        "{refused}"
    );
    // reading does not check the settings: `validate` does
    let unchecked: Calibration = serde_json::from_str(r#"{"replicates": 1}"#).unwrap();
    assert!(matches!(
        unchecked.validate(),
        Err(Error::InvalidControl(_))
    ));

    let (spec, columns) = small();
    let per_node = Control {
        stop: StopControl::PerNode(2.0),
        ..Control::default()
    };
    let model = CompiledStergm::new(
        ModelInput::new(&spec, &SMALL),
        None,
        50,
        columns,
        [],
        per_node,
    )
    .unwrap();
    let report = model
        .calibrate(&calibration, &mut Xoshiro256StarStar::seed_from_u64(1))
        .unwrap();
    let json: serde_json::Value = serde_json::to_value(&report).unwrap();
    assert_eq!(json["candidates"].as_array().unwrap().len(), 2);
    assert_eq!(json["candidates"][0]["per_node"], 0.5);
    // without a persistence model, the formation spec's 5 statistics count
    // both the formations and the dissolutions
    let flows = json["flows"].as_array().unwrap();
    assert_eq!(flows.len(), 10);
    for (k, flow) in flows.iter().enumerate() {
        let (direction, index) = if k < 5 {
            ("formation", k)
        } else {
            ("dissolution", k - 5)
        };
        assert_eq!(flow["direction"], direction);
        assert_eq!(flow["statistic_index"], index);
    }
    let mut keys: Vec<&str> = flows[0]
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .collect();
    keys.sort_unstable();
    assert_eq!(
        keys,
        [
            "direction",
            "mean",
            "needed",
            "sd",
            "statistic_index",
            "tested"
        ]
    );
}

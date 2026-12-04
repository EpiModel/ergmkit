//! Model specs: ergm's names, coefficients by name, change statistics,
//! blocks, validation and JSON.

use ergmkit::{
    AttributeColumn, AttributeSpec, BlockSpec, Columns, CompiledStergm, Control, Draw, Dyad, Error,
    ModelInput, ModelSpec, Sampler, TermSpec,
};
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

fn race_age() -> Vec<AttributeSpec> {
    vec![
        AttributeSpec::categorical("race", &["B", "H", "W"]),
        AttributeSpec::numeric("age"),
    ]
}

#[test]
fn names_follow_ergm() {
    let spec = ModelSpec::new(
        race_age(),
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch {
                attr: "race".into(),
                diff: false,
                levels: None,
            },
            TermSpec::NodeMatch {
                attr: "race".into(),
                diff: true,
                levels: None,
            },
            TermSpec::NodeMatch {
                attr: "race".into(),
                diff: false,
                levels: Some(vec!["B".into(), "W".into()]),
            },
            TermSpec::NodeFactor {
                attr: "race".into(),
            },
            TermSpec::NodeMix {
                attr: "race".into(),
            },
            TermSpec::NodeCov { attr: "age".into() },
            TermSpec::AbsDiff {
                attr: "age".into(),
                pow: 1.0,
            },
            TermSpec::AbsDiff {
                attr: "age".into(),
                pow: 2.0,
            },
            TermSpec::Concurrent,
            TermSpec::DegRange { from: 3 },
            TermSpec::Isolates,
        ],
    );
    let expected = [
        "edges",
        "nodematch.race",
        "nodematch.race.B",
        "nodematch.race.H",
        "nodematch.race.W",
        "nodematch.race",
        "nodefactor.race.B",
        "nodefactor.race.H",
        "nodefactor.race.W",
        "mix.race.B.B",
        "mix.race.B.H",
        "mix.race.H.H",
        "mix.race.B.W",
        "mix.race.H.W",
        "mix.race.W.W",
        "nodecov.age",
        "absdiff.age",
        "absdiff2.age",
        "concurrent",
        "deg3+",
        "isolates",
    ];
    assert_eq!(spec.names().unwrap(), expected);
    assert_eq!(spec.n_stats().unwrap(), expected.len());
    let n = 30;
    let columns = vec![
        (
            "race".to_owned(),
            AttributeColumn::Codes((0..n).map(|v| v % 3).collect()),
        ),
        (
            "age".to_owned(),
            AttributeColumn::Values((0..n).map(|v| 20.0 + f64::from(v)).collect()),
        ),
    ];
    let stats = spec
        .change_stats(
            n,
            columns,
            &[Dyad::new(0, 1)],
            &[Dyad::new(0, 3), Dyad::new(0, 1)],
        )
        .unwrap();
    assert_eq!(stats.len(), 2 * expected.len());
    // edges, then nodematch(race): nodes 0 and 3 have the same race
    assert_eq!(stats[..2], [1.0, 1.0]);
}

#[test]
fn coefficients_by_name() {
    let spec = ModelSpec::new(
        race_age(),
        vec![
            TermSpec::Edges,
            TermSpec::NodeFactor {
                attr: "race".into(),
            },
            TermSpec::NodeMatch {
                attr: "race".into(),
                diff: true,
                levels: None,
            },
        ],
    );
    // a fit that dropped nodefactor's first level, with offsets
    let names = [
        "edges",
        "nodefactor.race.H",
        "nodefactor.race.W",
        "offset(nodematch.race.B)",
        "nodematch.race.W",
    ];
    let values = [-5.0, 0.2, 0.3, f64::NEG_INFINITY, 0.7];
    let coefs = spec.coefs_by_name(&names, &values).unwrap();
    assert_eq!(coefs, [-5.0, 0.0, 0.2, 0.3, f64::NEG_INFINITY, 0.0, 0.7]);
    assert_eq!(spec.coef_index(&names).unwrap(), [0, 2, 3, 4, 6]);
    // owned names too, as a binding holds them
    let owned: Vec<String> = names.iter().map(|&s| s.to_owned()).collect();
    assert_eq!(spec.coef_index(&owned).unwrap(), [0, 2, 3, 4, 6]);
    assert_eq!(spec.coefs_by_name(&owned, &values).unwrap(), coefs);
    assert!(matches!(
        spec.coef_index(&["nodefactor.race.X"]),
        Err(Error::CoefNames(_))
    ));
    assert!(matches!(
        spec.coef_index(&["edges", "offset(edges)"]),
        Err(Error::CoefNames(_))
    ));
    assert!(matches!(
        spec.coefs_by_name(&names[..2], &values),
        Err(Error::CoefNames(_))
    ));
    // the same name twice in the spec cannot be matched
    let twice = ModelSpec::new(race_age(), vec![TermSpec::Edges, TermSpec::Edges]);
    let e = twice.coef_index(&["edges"]).unwrap_err();
    assert_eq!(
        e.to_string(),
        "coefficient names: `edges` matches several statistics"
    );
}

#[test]
fn constructors_make_the_variants() {
    assert_eq!(
        AttributeSpec::categorical(String::from("race"), &[String::from("B"), "H".into()]),
        AttributeSpec::categorical("race", &["B", "H"])
    );
    assert_eq!(
        TermSpec::nodematch("race"),
        TermSpec::NodeMatch {
            attr: "race".into(),
            diff: false,
            levels: None,
        }
    );
    assert_eq!(
        TermSpec::nodematch_diff("race"),
        TermSpec::NodeMatch {
            attr: "race".into(),
            diff: true,
            levels: None,
        }
    );
    assert_eq!(
        TermSpec::nodematch_among("race", &["B", "W"]),
        TermSpec::NodeMatch {
            attr: "race".into(),
            diff: false,
            levels: Some(vec!["B".into(), "W".into()]),
        }
    );
    assert_eq!(
        TermSpec::nodefactor("race"),
        TermSpec::NodeFactor {
            attr: "race".into()
        }
    );
    assert_eq!(
        TermSpec::nodemix("race"),
        TermSpec::NodeMix {
            attr: "race".into()
        }
    );
    assert_eq!(
        TermSpec::nodecov("age"),
        TermSpec::NodeCov { attr: "age".into() }
    );
    assert_eq!(
        TermSpec::absdiff("age", 2.0),
        TermSpec::AbsDiff {
            attr: "age".into(),
            pow: 2.0
        }
    );
    assert_eq!(TermSpec::degrange(3), TermSpec::DegRange { from: 3 });
}

#[test]
fn blocks_are_structural_zeros() {
    let mut spec = ModelSpec::new(
        vec![AttributeSpec::categorical("sex", &["F", "M"])],
        vec![TermSpec::Edges, TermSpec::NodeFactor { attr: "sex".into() }],
    );
    spec.blocks = vec![BlockSpec {
        attr: "sex".into(),
        pairs: vec![["F".into(), "F".into()], ["M".into(), "M".into()]],
    }];
    assert_eq!(spec.n_stats().unwrap(), 3);
    assert_eq!(spec.names().unwrap().len(), 3);
    let n = 400;
    let codes: Vec<u32> = (0..n).map(|v| v % 2).collect();
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    for draw in [Draw::Types, Draw::Thinning] {
        let columns: Columns = vec![("sex".to_owned(), AttributeColumn::Codes(codes.clone()))];
        let control = Control {
            sampler: Sampler::Exact(draw),
            ..Control::default()
        };
        let mut model = CompiledStergm::new(
            ModelInput::new(&spec, &[-4.0, 0.0, 0.0]),
            None,
            n,
            columns,
            [],
            control,
        )
        .unwrap();
        assert_eq!(model.step(&mut rng).unwrap(), 0);
        let e = model.network().edges();
        assert!(e.len() > 100);
        assert!(
            e.iter()
                .all(|d| codes[d.low() as usize] != codes[d.high() as usize])
        );
    }
}

#[test]
fn invalid_specs_are_refused() {
    let bad = |terms: Vec<TermSpec>| {
        let r = ModelSpec::new(race_age(), terms).validate();
        assert!(matches!(r, Err(Error::InvalidSpec(_))), "{r:?}");
    };
    bad(vec![TermSpec::NodeFactor { attr: "sex".into() }]);
    bad(vec![TermSpec::NodeFactor { attr: "age".into() }]);
    bad(vec![TermSpec::NodeCov {
        attr: "race".into(),
    }]);
    bad(vec![TermSpec::NodeMatch {
        attr: "race".into(),
        diff: true,
        levels: Some(vec!["B".into()]),
    }]);
    bad(vec![TermSpec::NodeMatch {
        attr: "race".into(),
        diff: false,
        levels: Some(vec!["Q".into()]),
    }]);
    bad(vec![TermSpec::AbsDiff {
        attr: "age".into(),
        pow: f64::NAN,
    }]);
    // equal values would make an infinite statistic
    bad(vec![TermSpec::AbsDiff {
        attr: "age".into(),
        pow: -0.5,
    }]);
    bad(vec![TermSpec::DegRange { from: 0 }]);
    let e = ModelSpec::new(race_age(), vec![TermSpec::degrange(0)])
        .validate()
        .unwrap_err();
    assert_eq!(
        e.to_string(),
        "invalid model spec: degrange(from = 0) is constant: use from >= 1"
    );
    // nodematch's chosen levels are among the attribute's first 64
    let levels: Vec<String> = (0..70).map(|l| l.to_string()).collect();
    let many = |chosen: &[&str]| {
        ModelSpec::new(
            vec![AttributeSpec::categorical("grp", &levels)],
            vec![TermSpec::nodematch_among("grp", chosen)],
        )
        .validate()
    };
    assert!(many(&["0", "63"]).is_ok());
    assert_eq!(
        many(&["0", "64"]).unwrap_err().to_string(),
        "invalid model spec: nodematch(`grp`): level `64` is not among the attribute's first 64 \
         levels, where the chosen levels must be"
    );
    let twice = ModelSpec::new(
        vec![AttributeSpec::categorical("race", &["B", "B"])],
        vec![TermSpec::Edges],
    );
    assert!(twice.validate().is_err());
    let mut old = ModelSpec::new(race_age(), vec![TermSpec::Edges]);
    old.version = 2;
    assert!(old.validate().is_err());
    // columns of the wrong kind, missing, unknown or twice
    let spec = ModelSpec::new(race_age(), vec![TermSpec::Edges]);
    let values = || AttributeColumn::Values(vec![0.0, 1.0]);
    let codes = || AttributeColumn::Codes(vec![0, 1]);
    let stats = |columns: Columns| spec.change_stats(2, columns, &[], &[]);
    let name = |n: &str| n.to_owned();
    assert!(stats(vec![(name("race"), codes()), (name("age"), values())]).is_ok());
    assert!(matches!(
        stats(vec![(name("race"), values()), (name("age"), values())]),
        Err(Error::AttributeKind {
            expected: "codes",
            ..
        })
    ));
    assert!(matches!(
        stats(vec![(name("race"), codes()), (name("age"), codes())]),
        Err(Error::AttributeKind {
            expected: "values",
            ..
        })
    ));
    assert!(matches!(
        stats(vec![(name("race"), codes())]),
        Err(Error::MissingAttribute(_))
    ));
    let extra = vec![
        (name("race"), codes()),
        (name("age"), values()),
        (name("sex"), codes()),
    ];
    assert!(matches!(stats(extra), Err(Error::UnknownAttribute(_))));
    let twice = vec![
        (name("race"), codes()),
        (name("age"), values()),
        (name("race"), codes()),
    ];
    assert!(matches!(stats(twice), Err(Error::DuplicateAttribute(_))));
}

#[cfg(feature = "serde")]
#[test]
fn json_round_trip() {
    let text = r#"{"ergmkit": 1,
        "attributes": [{"name": "race", "levels": ["B", "H", "W"]}, {"name": "age", "numeric": true}],
        "terms": [{"term": "edges"}, {"term": "nodematch", "attr": "race", "diff": true},
                  {"term": "nodematch", "attr": "race", "levels": ["B"]},
                  {"term": "nodefactor", "attr": "race"}, {"term": "absdiff", "attr": "age"},
                  {"term": "absdiff", "attr": "age", "pow": 2}, {"term": "degrange", "from": 3},
                  {"term": "concurrent"}],
        "blocks": [{"attr": "race", "pairs": [["B", "W"]]}]}"#;
    let spec: ModelSpec = serde_json::from_str(text).unwrap();
    spec.validate().unwrap();
    assert_eq!(
        spec.terms[4],
        TermSpec::AbsDiff {
            attr: "age".into(),
            pow: 1.0
        }
    );
    assert_eq!(spec.n_stats().unwrap(), 1 + 3 + 1 + 3 + 1 + 1 + 1 + 1);
    assert_eq!(spec.names().unwrap().len(), spec.n_stats().unwrap());
    let back: ModelSpec = serde_json::from_str(&serde_json::to_string(&spec).unwrap()).unwrap();
    assert_eq!(back, spec);
    // unknown fields and terms are errors
    assert!(
        serde_json::from_str::<ModelSpec>(
            r#"{"ergmkit": 1, "attributes": [], "terms": [], "x": 1}"#
        )
        .is_err()
    );
    let unknown = r#"{"ergmkit": 1, "attributes": [], "terms": [{"term": "gwesp", "decay": 0.5}]}"#;
    assert!(serde_json::from_str::<ModelSpec>(unknown).is_err());
    for term in [
        r#"{"term": "edges", "attr": "x"}"#,
        r#"{"term": "concurrent", "by": "race"}"#,
        r#"{"term": "nodefactor"}"#,
    ] {
        let text = format!(r#"{{"ergmkit": 1, "attributes": [], "terms": [{term}]}}"#);
        assert!(serde_json::from_str::<ModelSpec>(&text).is_err(), "{term}");
    }
}

/// The reference example of the format (`examples/spec-example.json`): every
/// term, a numeric attribute and blocks; 21 statistics, as ergm names them.
#[cfg(feature = "serde")]
#[test]
fn example_spec_file() {
    let text = include_str!("../examples/spec-example.json");
    let spec: ModelSpec = serde_json::from_str(text).unwrap();
    spec.validate().unwrap();
    let mut expected = vec!["edges".to_owned()];
    expected.extend((1..=5).map(|l| format!("nodematch.age.grp.{l}")));
    expected.extend(["B", "H", "W"].map(|l| format!("nodefactor.race.{l}")));
    expected.push("nodematch.race".to_owned());
    for (a, b) in [
        ("I", "I"),
        ("I", "R"),
        ("R", "R"),
        ("I", "V"),
        ("R", "V"),
        ("V", "V"),
    ] {
        expected.push(format!("mix.role.class.{a}.{b}"));
    }
    expected.extend(
        [
            "nodecov.age",
            "absdiff0.5.age",
            "concurrent",
            "deg3+",
            "isolates",
        ]
        .map(str::to_owned),
    );
    assert_eq!(spec.names().unwrap(), expected);
    assert_eq!(spec.n_stats().unwrap(), expected.len());
    assert_eq!(
        spec.blocks[0].pairs,
        [
            ["I".to_owned(), "I".to_owned()],
            ["R".to_owned(), "R".to_owned()]
        ]
    );
    // it builds: 21 statistics (the blocks are not among them)
    let n = 20;
    let columns = spec
        .attributes
        .iter()
        .map(|a| {
            let column = if a.numeric {
                AttributeColumn::Values((0..n).map(|v| 20.0 + f64::from(v)).collect())
            } else {
                AttributeColumn::Codes((0..n).map(|v| v % a.levels.len() as u32).collect())
            };
            (a.name.clone(), column)
        })
        .collect();
    assert_eq!(
        spec.change_stats(n, columns, &[], &[Dyad::new(0, 1)])
            .unwrap()
            .len(),
        21
    );
    let back: ModelSpec = serde_json::from_str(&serde_json::to_string(&spec).unwrap()).unwrap();
    assert_eq!(back, spec);
}

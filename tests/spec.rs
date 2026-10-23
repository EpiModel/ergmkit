//! Model specs: ergm's names, coefficients by name, models built from specs
//! (the same chains as the hand-written ones), blocks, validation and JSON.

use ergmkit::{
    AttrColumn, AttrSpec, BlockSpec, DiscordTnt, DynNet, Error, ModelSpec, Rng, StergmModel, TergmControl,
    TergmStop, TermSpec,
};
use ergmkit::{
    Model,
    term::{DegRange, Edges, NodeFactor, NodeMatch},
};

fn race_age() -> Vec<AttrSpec> {
    vec![AttrSpec::categorical("race", &["B", "H", "W"]), AttrSpec::numeric("age")]
}

#[test]
fn names_follow_ergm() {
    let spec = ModelSpec::new(
        race_age(),
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch { attr: "race".into(), diff: false, levels: None },
            TermSpec::NodeMatch { attr: "race".into(), diff: true, levels: None },
            TermSpec::NodeMatch {
                attr: "race".into(),
                diff: false,
                levels: Some(vec!["B".into(), "W".into()]),
            },
            TermSpec::NodeFactor { attr: "race".into() },
            TermSpec::NodeMix { attr: "race".into() },
            TermSpec::NodeCov { attr: "age".into() },
            TermSpec::AbsDiff { attr: "age".into(), pow: 1.0 },
            TermSpec::AbsDiff { attr: "age".into(), pow: 2.0 },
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
    let n = 30;
    let attrs = spec
        .attributes(
            n,
            vec![
                AttrColumn::Codes((0..n as u32).map(|v| v % 3).collect()),
                AttrColumn::Values((0..n).map(|v| 20.0 + v as f64).collect()),
            ],
        )
        .unwrap();
    assert_eq!(spec.build(&attrs).unwrap().len(), expected.len());
}

#[test]
fn coefficients_by_name() {
    let spec = ModelSpec::new(
        race_age(),
        vec![
            TermSpec::Edges,
            TermSpec::NodeFactor { attr: "race".into() },
            TermSpec::NodeMatch { attr: "race".into(), diff: true, levels: None },
        ],
    );
    // a fit that dropped nodefactor's first level, with offsets
    let names =
        ["edges", "nodefactor.race.H", "nodefactor.race.W", "offset(nodematch.race.B)", "nodematch.race.W"];
    let values = [-5.0, 0.2, 0.3, f64::NEG_INFINITY, 0.7];
    let coefs = spec.coefs_by_name(&names, &values).unwrap();
    assert_eq!(coefs, [-5.0, 0.0, 0.2, 0.3, f64::NEG_INFINITY, 0.0, 0.7]);
    assert_eq!(spec.coef_index(&names).unwrap(), [0, 2, 3, 4, 6]);
    assert!(matches!(spec.coef_index(&["nodefactor.race.X"]), Err(Error::InvalidSpec(_))));
    assert!(matches!(spec.coef_index(&["edges", "offset(edges)"]), Err(Error::InvalidSpec(_))));
    // the same name twice in the spec cannot be matched
    let twice = ModelSpec::new(race_age(), vec![TermSpec::Edges, TermSpec::Edges]);
    assert!(matches!(twice.coef_index(&["edges"]), Err(Error::InvalidSpec(_))));
}

/// EpiModelHIV-p's main network as a spec: the same model as built from its
/// terms by hand, so the same chain from the same seed.
#[test]
fn spec_model_gives_the_hand_written_chain() {
    let levels = |k: u32| (0..k).map(|l| l.to_string()).collect::<Vec<_>>();
    let cat = |name: &str, k: u32| AttrSpec { name: name.into(), levels: levels(k), numeric: false };
    let attributes = vec![cat("age.grp", 5), cat("race", 3), cat("deg.casl", 4), cat("role.class", 3)];
    let formation = ModelSpec::new(
        attributes.clone(),
        vec![
            TermSpec::Edges,
            TermSpec::NodeMatch { attr: "age.grp".into(), diff: true, levels: None },
            TermSpec::NodeFactor { attr: "age.grp".into() },
            TermSpec::NodeMatch { attr: "race".into(), diff: false, levels: None },
            TermSpec::NodeFactor { attr: "race".into() },
            TermSpec::NodeFactor { attr: "deg.casl".into() },
            TermSpec::Concurrent,
            TermSpec::DegRange { from: 3 },
            TermSpec::NodeMatch { attr: "role.class".into(), diff: true, levels: None },
        ],
    );
    let persistence = ModelSpec::new(
        attributes,
        vec![TermSpec::Edges, TermSpec::NodeMatch { attr: "age.grp".into(), diff: true, levels: None }],
    );
    let n = 1_000u32;
    let mut pop = Rng::seed_from(3);
    let columns: Vec<Vec<u32>> =
        [5, 3, 4, 3].iter().map(|&k| (0..n).map(|_| pop.below(k)).collect()).collect();
    let attrs =
        formation.attributes(n as usize, columns.into_iter().map(AttrColumn::Codes).collect()).unwrap();
    let mut form = vec![0.1; 24];
    form[0] = -7.0;
    form[19] = -1.5;
    form[20] = f64::NEG_INFINITY;
    form[21] = f64::NEG_INFINITY;
    form[22] = f64::NEG_INFINITY;
    let pers = [3.0, 0.2, 0.1, 0.0, 0.3, 0.4];

    let built = StergmModel {
        formation: formation.build(&attrs).unwrap(),
        persistence: Some(persistence.build(&attrs).unwrap()),
    };
    let (age, race, deg, role) = (
        attrs.get("age.grp").unwrap(),
        attrs.get("race").unwrap(),
        attrs.get("deg.casl").unwrap(),
        attrs.get("role.class").unwrap(),
    );
    let reference = StergmModel {
        formation: Model::new()
            .with(Edges)
            .with(NodeMatch::diff(age))
            .with(NodeFactor::new(age))
            .with(NodeMatch::new(race))
            .with(NodeFactor::new(race))
            .with(NodeFactor::new(deg))
            .with(DegRange::concurrent())
            .with(DegRange::from(3))
            .with(NodeMatch::diff(role)),
        persistence: Some(Model::new().with(Edges).with(NodeMatch::diff(age))),
    };
    let mut edges = Vec::new();
    for model in [&built, &reference] {
        let coefs = model.coefs(&form, Some(&pers)).unwrap();
        let mut rng = Rng::seed_from(11);
        let mut dn = DynNet::new(n, []);
        let proposal = DiscordTnt::new(0.5).unwrap();
        let mut stop = TergmStop::new(TergmControl::default()).unwrap();
        let mh: Vec<u32> =
            (0..10).map(|_| dn.step(model, &coefs, &attrs, &proposal, &mut stop, &mut rng)).collect();
        edges.push((mh, dn.network().edges().to_vec()));
    }
    assert!(edges[0].1.len() > 1, "{} edges", edges[0].1.len());
    assert_eq!(edges[0], edges[1]);
}

#[test]
fn blocks_are_structural_zeros() {
    let mut spec = ModelSpec::new(
        vec![AttrSpec::categorical("sex", &["F", "M"])],
        vec![TermSpec::Edges, TermSpec::NodeFactor { attr: "sex".into() }],
    );
    spec.blocks = vec![BlockSpec {
        attr: "sex".into(),
        pairs: vec![["F".into(), "F".into()], ["M".into(), "M".into()]],
    }];
    assert_eq!(spec.n_stats().unwrap(), 3);
    let n = 400;
    let codes: Vec<u32> = (0..n as u32).map(|v| v % 2).collect();
    let attrs = spec.attributes(n, vec![AttrColumn::Codes(codes.clone())]).unwrap();
    let model = spec.build(&attrs).unwrap();
    assert_eq!(model.len(), 3 + 3);
    let coefs = spec.coefs(&model, &[-4.0, 0.0, 0.0]).unwrap();
    let mut rng = Rng::seed_from(1);
    for thinned in [false, true] {
        let mut dn = DynNet::new(n as u32, []);
        if thinned {
            dn.draw_dyadindep_thinned(&model, &coefs, &attrs, &mut rng).unwrap();
        } else {
            dn.draw_dyadindep(&model, &coefs, &attrs, &mut rng).unwrap();
        }
        let e = dn.network().edges();
        assert!(e.len() > 100);
        assert!(e.iter().all(|d| codes[d.low() as usize] != codes[d.high() as usize]));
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
    bad(vec![TermSpec::NodeCov { attr: "race".into() }]);
    bad(vec![TermSpec::NodeMatch { attr: "race".into(), diff: true, levels: Some(vec!["B".into()]) }]);
    bad(vec![TermSpec::NodeMatch { attr: "race".into(), diff: false, levels: Some(vec!["Q".into()]) }]);
    bad(vec![TermSpec::AbsDiff { attr: "age".into(), pow: f64::NAN }]);
    bad(vec![TermSpec::DegRange { from: 0 }]);
    let twice = ModelSpec::new(vec![AttrSpec::categorical("race", &["B", "B"])], vec![TermSpec::Edges]);
    assert!(twice.validate().is_err());
    let mut old = ModelSpec::new(race_age(), vec![TermSpec::Edges]);
    old.version = 2;
    assert!(old.validate().is_err());
    // columns of the wrong kind
    let spec = ModelSpec::new(race_age(), vec![TermSpec::Edges]);
    let r = spec.attributes(2, vec![AttrColumn::Values(vec![0.0, 1.0]), AttrColumn::Values(vec![0.0, 1.0])]);
    assert!(matches!(r, Err(Error::InvalidSpec(_))));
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
    assert_eq!(spec.terms[4], TermSpec::AbsDiff { attr: "age".into(), pow: 1.0 });
    assert_eq!(spec.n_stats().unwrap(), 1 + 3 + 1 + 3 + 1 + 1 + 1 + 1);
    let back: ModelSpec = serde_json::from_str(&serde_json::to_string(&spec).unwrap()).unwrap();
    assert_eq!(back, spec);
    // unknown fields and terms are errors
    assert!(
        serde_json::from_str::<ModelSpec>(r#"{"ergmkit": 1, "attributes": [], "terms": [], "x": 1}"#)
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
    for (a, b) in [("I", "I"), ("I", "R"), ("R", "R"), ("I", "V"), ("R", "V"), ("V", "V")] {
        expected.push(format!("mix.role.class.{a}.{b}"));
    }
    expected.extend(["nodecov.age", "absdiff0.5.age", "concurrent", "deg3+", "isolates"].map(str::to_owned));
    assert_eq!(spec.names().unwrap(), expected);
    assert_eq!(spec.blocks[0].pairs, [["I".to_owned(), "I".to_owned()], ["R".to_owned(), "R".to_owned()]]);
    // it builds: 21 statistics and the blocks' nodemix (6 cells)
    let n = 20;
    let columns = spec
        .attributes
        .iter()
        .map(|a| {
            if a.numeric {
                AttrColumn::Values((0..n).map(|v| 20.0 + f64::from(v)).collect())
            } else {
                AttrColumn::Codes((0..n).map(|v| v % a.levels.len() as u32).collect())
            }
        })
        .collect();
    let attrs = spec.attributes(n as usize, columns).unwrap();
    assert_eq!(spec.build(&attrs).unwrap().len(), 21 + 6);
    let back: ModelSpec = serde_json::from_str(&serde_json::to_string(&spec).unwrap()).unwrap();
    assert_eq!(back, spec);
}

//! Calibrating the number of proposals per node: on a small network at
//! equilibrium, too few proposals fall short of the reference, the dissolutions
//! of the reference match their exact expectation, and the model is left as
//! it was; steps without proposals and invalid settings are refused.

use ergmkit::{
    AttributeColumn, AttributeSpec, BlockSpec, Calibration, CalibrationReport, Candidate,
    CompiledStergm, Control, Draw, Dyad, Error, FlowDirection, ModelInput, ModelSpec, Network,
    Sampler, StopControl, TermSpec,
};
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

const N: u32 = 400;
const PERSIST: f64 = 2.0;

/// Each flow's direction and the position of its statistic in its spec.
fn flow_statistics(report: &CalibrationReport) -> Vec<(FlowDirection, usize)> {
    report
        .flows
        .iter()
        .map(|f| (f.direction, f.statistic_index))
        .collect()
}

/// Formation `~ edges + concurrent` (`~ edges` if not `concurrent`),
/// persistence `~ edges`, at equilibrium (about 160 edges, 19 formations per
/// step) after steps from the empty network.
fn model(sampler: Sampler, concurrent: bool) -> CompiledStergm {
    let terms = if concurrent {
        vec![TermSpec::Edges, TermSpec::Concurrent]
    } else {
        vec![TermSpec::Edges]
    };
    let coefs = [-8.0, -0.5];
    let formation = ModelSpec::new(vec![], terms);
    let persistence = ModelSpec::new(vec![], vec![TermSpec::Edges]);
    let control = Control {
        stop: StopControl::PerNode(8.0),
        sampler,
        ..Control::default()
    };
    let formation_input = ModelInput::new(&formation, &coefs[..formation.terms.len()]);
    let mut model = CompiledStergm::new(
        formation_input,
        Some(ModelInput::new(&persistence, &[PERSIST])),
        N,
        vec![],
        [],
        control,
    )
    .unwrap();
    let mut rng = Xoshiro256StarStar::seed_from_u64(3);
    for _ in 0..40 {
        model.step(&mut rng).unwrap();
    }
    model
}

#[test]
fn too_few_proposals_fall_short() {
    let model = model(Sampler::Chain, true);
    let edges = model.network().edges().to_vec();
    let calibration = Calibration {
        ladder: vec![0.02, 0.5, 2.0, 4.0],
        reference: 8.0,
        replicates: 800,
        margin: 0.1,
        ..Calibration::default()
    };
    let report = model
        .calibrate(&calibration, &mut Xoshiro256StarStar::seed_from_u64(4))
        .unwrap();
    assert_eq!(
        model.network().edges(),
        edges.as_slice(),
        "the model is left as it was"
    );

    assert_eq!(
        flow_statistics(&report),
        [
            (FlowDirection::Formation, 0),
            (FlowDirection::Formation, 1),
            (FlowDirection::Dissolution, 0)
        ]
    );
    assert!(report.flows.iter().all(|f| f.tested), "{:?}", report.flows);
    // each edge of y0 dissolves with probability 1 - logistic(PERSIST)
    let dissolved = &report.flows[2];
    let expected = edges.len() as f64 / (1.0 + PERSIST.exp());
    let se = dissolved.sd / f64::from(calibration.replicates).sqrt();
    assert!(
        (dissolved.mean - expected).abs() < 4.0 * se,
        "{} vs {expected}",
        dissolved.mean
    );

    // 8 proposals per step cannot make 19 formations and as many dissolutions
    let short = &report.candidates[0];
    assert!(
        !short.passes && short.mean[0] < 0.5 * report.flows[0].mean,
        "{short:?}"
    );
    let threshold = report.threshold.expect("a candidate passes");
    assert!(threshold >= 0.5, "{report:?}");
    assert_eq!(report.per_node, Some(threshold * calibration.safety));
}

#[test]
fn only_steps_with_proposals_are_calibrated() {
    let calibration = Calibration {
        replicates: 2,
        ..Calibration::default()
    };
    let mut rng = Xoshiro256StarStar::seed_from_u64(5);
    // the separable step draws a dyad-independent formation model exactly
    let separable = model(Sampler::Separable, false);
    assert!(matches!(
        separable.calibrate(&calibration, &mut rng),
        Err(Error::Unsupported(_))
    ));
    assert!(
        model(Sampler::Separable, true)
            .calibrate(&calibration, &mut rng)
            .is_ok()
    );
    let formation = ModelSpec::new(vec![], vec![TermSpec::Edges]);
    let control = Control {
        sampler: Sampler::Exact(Draw::Thinning),
        ..Control::default()
    };
    let exact = CompiledStergm::new(
        ModelInput::new(&formation, &[-6.0]),
        None,
        N,
        vec![],
        [],
        control,
    )
    .unwrap();
    assert!(matches!(
        exact.calibrate(&calibration, &mut rng),
        Err(Error::Unsupported(_))
    ));

    let chain = model(Sampler::Chain, true);
    let bad = [
        Calibration {
            ladder: vec![],
            ..calibration.clone()
        },
        Calibration {
            ladder: vec![1.0, 0.5],
            ..calibration.clone()
        },
        Calibration {
            reference: 0.0,
            ..calibration.clone()
        },
        Calibration {
            ladder: vec![1.0, 16.0],
            ..calibration.clone()
        },
        Calibration {
            replicates: 1,
            ..calibration.clone()
        },
        Calibration {
            margin: f64::NAN,
            ..calibration.clone()
        },
        Calibration {
            alpha: 0.5,
            ..calibration.clone()
        },
        Calibration {
            safety: 0.5,
            ..calibration.clone()
        },
    ];
    for c in bad {
        assert!(
            matches!(chain.calibrate(&c, &mut rng), Err(Error::InvalidControl(_))),
            "{c:?}"
        );
    }
}

/// `~ edges` at 0 on two nodes, without persistence: every proposal toggles the
/// only dyad.
fn two_nodes() -> CompiledStergm {
    let formation = ModelSpec::new(vec![], vec![TermSpec::Edges]);
    CompiledStergm::new(
        ModelInput::new(&formation, &[0.0]),
        None,
        2,
        vec![],
        [],
        Control::default(),
    )
    .unwrap()
}

/// The generator after `sets` sets of 4 steps of [`two_nodes`] at `per_node`.
fn after_sets(sets: u32, per_node: f64) -> Xoshiro256StarStar {
    let mut rng = Xoshiro256StarStar::seed_from_u64(8);
    for _ in 0..4 * sets {
        let mut model = two_nodes();
        let mut control = model.control();
        control.stop = StopControl::PerNode(per_node);
        model.set_control(control).unwrap();
        model.step(&mut rng).unwrap();
    }
    rng
}

/// A calibration of [`two_nodes`] with 4 replicates, and its generator after.
fn calibrate_two_nodes(
    ladder: &[f64],
    reference: f64,
    safety: f64,
) -> (CalibrationReport, Xoshiro256StarStar) {
    let calibration = Calibration {
        ladder: ladder.to_vec(),
        reference,
        replicates: 4,
        safety,
        ..Calibration::default()
    };
    let mut rng = Xoshiro256StarStar::seed_from_u64(8);
    let report = two_nodes().calibrate(&calibration, &mut rng).unwrap();
    (report, rng)
}

/// 1, 2 and 3 proposals against 7: the even number ends where it started, so
/// the middle candidate fails on both sets and the threshold is above it.
#[test]
fn a_failure_confirmed_above_moves_the_threshold_up() {
    let (report, rng) = calibrate_two_nodes(&[0.5, 1.0, 1.5], 3.5, 1.0);
    let judged: Vec<(bool, Option<bool>)> = report
        .candidates
        .iter()
        .map(|c| (c.passes, c.passes_retest))
        .collect();
    assert_eq!(
        judged,
        [(true, None), (false, Some(false)), (true, None)],
        "{report:?}"
    );
    assert_eq!(report.threshold, Some(1.5));
    assert_eq!(report.per_node, Some(1.5));
    assert_eq!(rng, after_sets(2, 3.5));
    #[cfg(feature = "serde")]
    {
        let json = serde_json::to_value(&report).unwrap();
        assert_eq!(json["candidates"][1]["passes_retest"], false);
    }

    // without a candidate above it, there is no threshold
    let (report, _) = calibrate_two_nodes(&[0.5, 1.0], 3.5, 1.0);
    assert_eq!(report.candidates[1].passes_retest, Some(false));
    assert_eq!((report.threshold, report.per_node), (None, None));
}

#[test]
fn without_a_failure_above_there_is_one_set() {
    let (report, rng) = calibrate_two_nodes(&[0.5, 1.5], 3.5, 1.0);
    assert!(report.candidates.iter().all(|c| c.passes_retest.is_none()));
    assert_eq!(report.per_node, Some(0.5));
    assert_eq!(rng, after_sets(1, 3.5));
}

/// The safety factor's products are read between the candidates: 0.9 makes 2
/// proposals and fails, so 0.5 is not the threshold.
#[test]
fn a_failing_product_moves_the_threshold_up() {
    let calibration = Calibration {
        ladder: vec![0.5, 1.5],
        reference: 3.5,
        replicates: 4,
        safety: 1.8,
        ..Calibration::default()
    };
    let mut rng = Xoshiro256StarStar::seed_from_u64(8);
    let report = two_nodes().calibrate(&calibration, &mut rng).unwrap();
    let read = |rows: &[Candidate]| -> Vec<(f64, bool)> {
        rows.iter().map(|c| (c.per_node, c.passes)).collect()
    };
    assert_eq!(read(&report.candidates), [(0.5, true), (1.5, true)]);
    assert_eq!(read(&report.products), [(0.9, false), (1.5 * 1.8, true)]);
    assert_eq!(report.threshold, Some(1.5));
    assert_eq!(report.per_node, Some(1.5 * 1.8));
}

/// 2.4 per node makes the reference's 5 proposals: it is recommended without
/// being read.
#[test]
fn a_product_with_the_reference_count_is_as_good_as_the_reference() {
    let calibration = Calibration {
        ladder: vec![1.5],
        reference: 2.5,
        replicates: 4,
        safety: 1.6,
        ..Calibration::default()
    };
    let mut rng = Xoshiro256StarStar::seed_from_u64(8);
    let report = two_nodes().calibrate(&calibration, &mut rng).unwrap();
    assert!(report.products.is_empty(), "{report:?}");
    assert_eq!(report.threshold, Some(1.5));
    assert_eq!(report.per_node, Some(1.5 * 1.6));
}

/// Candidates one `f64` apart, and products far beyond rounding of the
/// reference: none is taken for another.
#[test]
fn close_numbers_are_not_taken_for_one_another() {
    let decide = |ladder: &[f64], reference, safety| {
        let (report, _) = calibrate_two_nodes(ladder, reference, safety);
        (report.threshold, report.per_node)
    };
    // 2 proposals, which fail, and 3
    let adjacent = [1.249_999_999_999_999_8, 1.25];
    assert_eq!(decide(&adjacent, 2.5, 1.0), (Some(1.25), Some(1.25)));
    // their products make 7 and 8 proposals: the larger one fails against 9
    assert_eq!(decide(&adjacent, 4.5, 3.0), (None, None));
    assert_eq!(decide(&[1.5], 2.5, f64::MAX), (Some(1.5), None));
    assert_eq!(decide(&[0.5], 1.5, 3.000_000_001), (Some(0.5), None));
}

#[test]
fn reading_the_products_leaves_the_ladder_as_it_was() {
    for sampler in [Sampler::Chain, Sampler::Separable] {
        let calibrate = |safety: f64| {
            let calibration = Calibration {
                ladder: vec![0.5, 2.0],
                reference: 8.0,
                replicates: 20,
                safety,
                ..Calibration::default()
            };
            let mut rng = Xoshiro256StarStar::seed_from_u64(10);
            let report = model(sampler, true)
                .calibrate(&calibration, &mut rng)
                .unwrap();
            (report, rng)
        };
        // a safety factor of 1 adds no number, 3 adds 1.5 and 6
        let (ladder, ladder_rng) = calibrate(1.0);
        let (with_products, products_rng) = calibrate(3.0);
        let added: Vec<f64> = with_products.products.iter().map(|c| c.per_node).collect();
        assert_eq!(added, [1.5, 6.0]);
        assert!(ladder.products.is_empty(), "{:?}", ladder.products);
        assert_eq!(with_products.candidates, ladder.candidates);
        assert_eq!(with_products.flows, ladder.flows);
        assert!(ladder.candidates.iter().all(|c| c.passes_retest.is_none()));
        assert_eq!(products_rng, ladder_rng);
    }
}

#[test]
fn a_candidate_with_the_reference_count_is_refused() {
    // 0.2 and 0.6 per node both make 1 proposal on two nodes
    let calibration = Calibration {
        ladder: vec![0.2],
        reference: 0.6,
        replicates: 2,
        ..Calibration::default()
    };
    let mut rng = Xoshiro256StarStar::seed_from_u64(8);
    assert!(matches!(
        two_nodes().calibrate(&calibration, &mut rng),
        Err(Error::InvalidControl(_))
    ));
}

/// The separable step's candidates share the reference's dissolutions, so
/// they never decide: on a complete network, where the formation chain has
/// nothing to form, the dissolutions are reported but nothing is tested, no
/// candidate passes and there is no recommendation.
#[test]
fn separable_dissolutions_alone_recommend_nothing() {
    let n = 16u32;
    let complete: Vec<Dyad> = (0..n)
        .flat_map(|i| (i + 1..n).map(move |j| Dyad::new(i, j)))
        .collect();
    let formation = ModelSpec::new(vec![], vec![TermSpec::Concurrent]);
    let persistence = ModelSpec::new(vec![], vec![TermSpec::Edges]);
    let control = Control {
        sampler: Sampler::Separable,
        ..Control::default()
    };
    let model = CompiledStergm::new(
        ModelInput::new(&formation, &[0.0]),
        Some(ModelInput::new(&persistence, &[-100.0])),
        n,
        vec![],
        complete,
        control,
    )
    .unwrap();
    let calibration = Calibration {
        replicates: 4,
        ..Calibration::default()
    };
    let report = model
        .calibrate(&calibration, &mut Xoshiro256StarStar::seed_from_u64(6))
        .unwrap();
    assert_eq!(
        flow_statistics(&report),
        [
            (FlowDirection::Formation, 0),
            (FlowDirection::Dissolution, 0)
        ]
    );
    // every edge dissolves: the dissolutions are summarized, not tested
    assert!((report.flows[1].mean - 120.0).abs() < 1e-9, "{report:?}");
    assert!(report.flows.iter().all(|f| !f.tested), "{:?}", report.flows);
    assert_eq!(report.candidates.len(), calibration.ladder.len());
    assert!(report.candidates.iter().all(|c| !c.passes), "{report:?}");
    assert_eq!(report.threshold, None);
    assert_eq!(report.per_node, None);
}

/// Without a persistence model, the dissolutions are counted by the formation
/// spec's statistics, in its order; blocks are not statistics, so not flows.
#[test]
fn flows_follow_the_statistics_of_each_spec() {
    use FlowDirection::{Dissolution, Formation};
    let mut formation = ModelSpec::new(
        vec![AttributeSpec::categorical("sex", &["F", "M"])],
        vec![TermSpec::Edges, TermSpec::nodefactor("sex")],
    );
    formation.blocks = vec![BlockSpec {
        attr: "sex".into(),
        pairs: vec![["F".into(), "F".into()], ["M".into(), "M".into()]],
    }];
    let n_nodes = 40;
    let control = Control {
        stop: StopControl::PerNode(4.0),
        ..Control::default()
    };
    let mut model = CompiledStergm::new(
        ModelInput::new(&formation, &[-3.0, 0.0, 0.0]),
        None,
        n_nodes,
        vec![(
            "sex".to_owned(),
            AttributeColumn::Codes((0..n_nodes).map(|v| v % 2).collect()),
        )],
        [],
        control,
    )
    .unwrap();
    let mut rng = Xoshiro256StarStar::seed_from_u64(7);
    for _ in 0..10 {
        model.step(&mut rng).unwrap();
    }
    let calibration = Calibration {
        ladder: vec![0.5],
        reference: 2.0,
        replicates: 4,
        ..Calibration::default()
    };
    let report = model.calibrate(&calibration, &mut rng).unwrap();
    assert_eq!(
        flow_statistics(&report),
        [
            (Formation, 0),
            (Formation, 1),
            (Formation, 2),
            (Dissolution, 0),
            (Dissolution, 1),
            (Dissolution, 2)
        ]
    );
    // every edge joins an F and an M: each nodefactor flow is the edges flow
    let means: Vec<f64> = report.flows.iter().map(|f| f.mean).collect();
    assert!(means[0] > 0.0 && means[3] > 0.0, "{means:?}");
    assert_eq!(
        [means[1], means[2], means[4], means[5]],
        [means[0], means[0], means[3], means[3]]
    );
}

/// The flows of a step of `~ edges + concurrent` / `~ edges` from `y0` to
/// `y1`, by counting: formations, the change of `concurrent` from y0 to
/// y0 | y1, dissolutions.
fn counted_flows(y0: &Network, y1: &Network) -> [f64; 3] {
    let concurrent = |edges: &[Dyad]| {
        let mut degree = vec![0u32; N as usize];
        for d in edges {
            degree[d.low() as usize] += 1;
            degree[d.high() as usize] += 1;
        }
        degree.iter().filter(|&&k| k >= 2).count() as f64
    };
    let formed: Vec<Dyad> = y1
        .edges()
        .iter()
        .copied()
        .filter(|&d| !y0.contains(d))
        .collect();
    let union: Vec<Dyad> = y0
        .edges()
        .iter()
        .copied()
        .chain(formed.iter().copied())
        .collect();
    let dissolved = y0.edges().iter().filter(|&&d| !y1.contains(d)).count();
    [
        formed.len() as f64,
        concurrent(&union) - concurrent(y0.edges()),
        dissolved as f64,
    ]
}

/// A step at `per_node` from the model's state, with `rng`: its flows.
fn step_flows(per_node: f64, rng: &mut Xoshiro256StarStar) -> [f64; 3] {
    let mut m = model(Sampler::Chain, true);
    let mut control = m.control();
    control.stop = StopControl::PerNode(per_node);
    m.set_control(control).unwrap();
    let y0 = m.network().clone();
    m.step(rng).unwrap();
    counted_flows(&y0, m.network())
}

#[test]
fn each_candidate_is_the_start_of_the_reference_step() {
    let calibration = Calibration {
        ladder: vec![0.5, 2.0],
        reference: 4.0,
        replicates: 2,
        ..Calibration::default()
    };
    let report = model(Sampler::Chain, true)
        .calibrate(&calibration, &mut Xoshiro256StarStar::seed_from_u64(9))
        .unwrap();
    // the replicates take the random numbers in turn, each the reference's
    // step: a candidate's replicate is a step at its own number from the
    // same random numbers
    let mut replay = Xoshiro256StarStar::seed_from_u64(9);
    let first = replay.clone();
    let reference = [step_flows(4.0, &mut replay), step_flows(4.0, &mut replay)];
    let mean = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|k| f64::midpoint(a[k], b[k]));
    let close = |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-9);
    let flows: Vec<f64> = report.flows.iter().map(|f| f.mean).collect();
    assert!(
        close(&flows, &mean(reference[0], reference[1])),
        "{flows:?} {reference:?}"
    );
    // 1 per node, 0.5 times the safety factor, is read as a candidate is
    let candidates = report.candidates.iter().zip(&calibration.ladder);
    for (candidate, &c) in candidates.chain(report.products.iter().zip(&[1.0])) {
        let mut rng = first.clone();
        let one = step_flows(c, &mut rng);
        let mut rng = first.clone();
        step_flows(4.0, &mut rng);
        let two = step_flows(c, &mut rng);
        assert!(
            close(&candidate.mean, &mean(one, two)),
            "{c}: {:?} {one:?} {two:?}",
            candidate.mean
        );
    }
}

//! Calibrating the number of proposals per node: on a small network at
//! equilibrium, too few proposals fall short of the reference, the dissolutions
//! of the reference match their exact expectation, and the model is left as
//! it was; steps without proposals and invalid settings are refused.

use ergmkit::{
    Calibration, CompiledStergm, Control, Draw, Error, Mode, ModelSpec, Rng, StopControl, TermSpec,
};

const N: u32 = 400;
const PERSIST: f64 = 2.0;

/// Formation `~ edges + concurrent` (`~ edges` if not `concurrent`),
/// persistence `~ edges`, at equilibrium (about 160 edges, 19 formations per
/// step) after steps from the empty network.
fn model(mode: Mode, concurrent: bool) -> CompiledStergm {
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
        mode,
        ..Control::default()
    };
    let form = (&formation, &coefs[..formation.terms.len()]);
    let mut model = CompiledStergm::new(
        form,
        Some((&persistence, &[PERSIST])),
        N,
        vec![],
        [],
        control,
    )
    .unwrap();
    let mut rng = Rng::seed_from(3);
    for _ in 0..40 {
        model.step(&mut rng);
    }
    model
}

#[test]
fn too_few_proposals_fall_short() {
    let model = model(Mode::Chain, true);
    let edges = model.network().edges().to_vec();
    let calibration = Calibration {
        ladder: vec![0.02, 0.5, 2.0, 4.0],
        reference: 8.0,
        replicates: 800,
        margin: 0.1,
        ..Calibration::default()
    };
    let report = model
        .calibrate(&calibration, &mut Rng::seed_from(4))
        .unwrap();
    assert_eq!(
        model.network().edges(),
        edges.as_slice(),
        "the model is left as it was"
    );

    let names: Vec<&str> = report.flows.iter().map(|f| f.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "formation: edges",
            "formation: concurrent",
            "dissolution: edges"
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
    let short = &report.rungs[0];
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
    let mut rng = Rng::seed_from(5);
    // the separable step draws a dyad-independent formation model exactly
    let separable = model(Mode::Separable, false);
    assert!(matches!(
        separable.calibrate(&calibration, &mut rng),
        Err(Error::Unsupported(_))
    ));
    assert!(
        model(Mode::Separable, true)
            .calibrate(&calibration, &mut rng)
            .is_ok()
    );
    let formation = ModelSpec::new(vec![], vec![TermSpec::Edges]);
    let control = Control {
        mode: Mode::Exact(Draw::Thinning),
        ..Control::default()
    };
    let exact = CompiledStergm::new((&formation, &[-6.0]), None, N, vec![], [], control).unwrap();
    assert!(matches!(
        exact.calibrate(&calibration, &mut rng),
        Err(Error::Unsupported(_))
    ));

    let chain = model(Mode::Chain, true);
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

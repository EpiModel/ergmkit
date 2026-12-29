//! The limits on coefficients and numeric values: what is refused, that nothing
//! changes then, that every sampler and the calibration run at the limits, and
//! that a rescaled attribute gives the same draws and calibration.

use ergmkit::{
    AttributeColumn, AttributeSpec, Calibration, CalibrationReport, Columns, CompiledStergm,
    Control, Draw, Dyad, Error, ModelInput, ModelSpec, Sampler, StopControl, TermSpec,
};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

/// 2^32, the largest magnitude of a coefficient or a value.
const LIMIT: f64 = 4_294_967_296.0;

/// The next `f64` above [`LIMIT`].
const BEYOND_LIMIT: f64 = LIMIT * (1.0 + f64::EPSILON);

const N_NODES: u32 = 32;

const SAMPLERS: [Sampler; 4] = [
    Sampler::Chain,
    Sampler::Separable,
    Sampler::Exact(Draw::Thinning),
    Sampler::Exact(Draw::Types),
];

/// Values alternating between `low` and `high`.
fn alternating(low: f64, high: f64) -> Columns {
    let values = (0..N_NODES)
        .map(|v| if v % 2 == 0 { low } else { high })
        .collect();
    vec![("x".to_owned(), AttributeColumn::Values(values))]
}

fn numeric(terms: Vec<TermSpec>) -> ModelSpec {
    ModelSpec::new(vec![AttributeSpec::numeric("x")], terms)
}

/// A model on [`N_NODES`] nodes and a few edges, with a persistence model where the
/// sampler can have one.
fn compile(
    sampler: Sampler,
    formation: ModelInput<'_>,
    persistence: ModelInput<'_>,
    columns: Columns,
) -> Result<CompiledStergm, Error> {
    let control = Control {
        stop: StopControl::PerNode(20.0),
        sampler,
        ..Control::default()
    };
    let persistence = matches!(sampler, Sampler::Chain | Sampler::Separable).then_some(persistence);
    let edges = [Dyad::new(0, 2), Dyad::new(1, 3), Dyad::new(4, 6)];
    CompiledStergm::new(formation, persistence, N_NODES, columns, edges, control)
}

/// `change` is refused with `refusal`, and `model` then steps as a copy that
/// never saw it.
fn assert_refusal_changes_nothing(
    model: &mut CompiledStergm,
    change: impl FnOnce(&mut CompiledStergm) -> Result<(), Error>,
    refusal: impl Fn(&Error) -> bool,
) {
    let mut untouched = model.clone();
    let error = change(model).unwrap_err();
    assert!(refusal(&error), "{error:?}");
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

#[test]
fn coefficients_beyond_the_limit_are_refused() {
    assert_eq!(BEYOND_LIMIT.to_bits(), LIMIT.to_bits() + 1);
    let edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges; 2]);
    let refusal = |value: f64| move |e: &Error| *e == Error::InvalidCoef { index: 1, value };
    for sampler in SAMPLERS {
        let new = |formation: &[f64], persistence: &[f64]| {
            compile(
                sampler,
                ModelInput::new(&edges, formation),
                ModelInput::new(&edges, persistence),
                Vec::new(),
            )
        };
        // the limit itself is accepted
        new(&[0.0, -LIMIT], &[0.0, -LIMIT]).unwrap();
        let mut model = new(&[-3.0, 0.0], &[1.0, 0.0]).unwrap();
        let persistence: Option<&[f64]> = model.persistence().map(|_| &[1.0, 0.0][..]);
        for beyond in [BEYOND_LIMIT, -BEYOND_LIMIT, 1e308] {
            let large = [0.0, beyond];
            let error = new(&large, &[1.0, 0.0]).unwrap_err();
            assert!(refusal(beyond)(&error), "{error:?}");
            assert_refusal_changes_nothing(
                &mut model,
                |m| m.set_coefs(&large, persistence),
                refusal(beyond),
            );
            if persistence.is_some() {
                assert_refusal_changes_nothing(
                    &mut model,
                    |m| m.set_coefs(&[-3.0, 0.0], Some(&large)),
                    refusal(beyond),
                );
            }
        }
    }
    let error = compile(
        Sampler::Chain,
        ModelInput::new(&edges, &[0.0, 1e18]),
        ModelInput::new(&edges, &[0.0, 0.0]),
        Vec::new(),
    )
    .unwrap_err();
    assert!(
        error.to_string().starts_with(
            "coefficient at index 1 (0 is first) is 1e18: finite coefficients are at most 2^32 (4294967296)"
        ),
        "{error}"
    );
}

/// A value beyond the limit is refused whatever the coefficients, here 0.
#[test]
fn values_beyond_the_limit_are_refused() {
    let spec = numeric(vec![TermSpec::nodecov("x"), TermSpec::absdiff("x", 1.0)]);
    let refusal = |value: f64| {
        move |e: &Error| {
            *e == Error::ValueOutOfRange {
                name: "x".to_owned(),
                node: 1,
                value,
            }
        }
    };
    let zeros: &[f64] = &[0.0, 0.0];
    let new = |columns: Columns| {
        compile(
            Sampler::Chain,
            ModelInput::new(&spec, zeros),
            ModelInput::new(&spec, zeros),
            columns,
        )
    };
    let mut model = new(alternating(-LIMIT, LIMIT)).unwrap();
    for beyond in [BEYOND_LIMIT, -BEYOND_LIMIT, 1e308] {
        let error = new(alternating(0.0, beyond)).unwrap_err();
        assert!(refusal(beyond)(&error), "{error:?}");
        assert_refusal_changes_nothing(
            &mut model,
            |m| m.replace_population(N_NODES, alternating(0.0, beyond), []),
            refusal(beyond),
        );
        let error = spec
            .change_stats(N_NODES, alternating(0.0, beyond), &[], &[])
            .unwrap_err();
        assert!(refusal(beyond)(&error), "{error:?}");
    }
    assert_eq!(
        new(alternating(0.0, 1e18)).unwrap_err().to_string(),
        "attribute `x`: node 1 has value 1e18, beyond 2^32 (4294967296) in magnitude; \
         divide the attribute's values by k and multiply each of its coefficients, in both models, by k \
         (k^pow for absdiff)"
    );
}

/// `absdiff`'s change between the smallest and the largest value is at most
/// 2^128, whatever its coefficient.
#[test]
fn absdiff_changes_beyond_their_limit_are_refused() {
    let spec = numeric(vec![TermSpec::absdiff("x", 4.0)]);
    let refusal = |e: &Error| {
        *e == Error::AbsDiffOutOfRange {
            name: "x".to_owned(),
            pow: 4.0,
        }
    };
    for coef in [0.0, -1.0, f64::NEG_INFINITY] {
        let coefs = [coef];
        let new = |columns: Columns| {
            compile(
                Sampler::Chain,
                ModelInput::new(&spec, &coefs),
                ModelInput::new(&spec, &coefs),
                columns,
            )
        };
        // (2^32)^4 = 2^128
        let mut model = new(alternating(0.0, LIMIT)).unwrap();
        let error = new(alternating(-1.0, LIMIT)).unwrap_err();
        assert!(refusal(&error), "{error:?}");
        assert_refusal_changes_nothing(
            &mut model,
            |m| m.replace_population(N_NODES, alternating(-1.0, LIMIT), []),
            refusal,
        );
    }
    let error = spec
        .change_stats(N_NODES, alternating(-1.0, LIMIT), &[], &[])
        .unwrap_err();
    assert!(refusal(&error), "{error:?}");
    assert!(
        error
            .to_string()
            .starts_with("attribute `x`: absdiff with pow 4 can change by more than 2^128"),
        "{error}"
    );
    // every accepted value passes up to pow 3
    numeric(vec![TermSpec::absdiff("x", 3.0)])
        .change_stats(N_NODES, alternating(-LIMIT, LIMIT), &[], &[])
        .unwrap();
}

/// Edges only between nodes of equal x (of x = 0 with `nodecov`): every other
/// dyad's eta is -2^64 or less.
#[test]
fn numeric_terms_are_drawn_at_the_limits() {
    let formation = numeric(vec![TermSpec::nodecov("x"), TermSpec::absdiff("x", 4.0)]);
    let persistence = numeric(vec![TermSpec::Edges, TermSpec::nodecov("x")]);
    for sampler in [
        Sampler::Chain,
        Sampler::Separable,
        Sampler::Exact(Draw::Thinning),
    ] {
        // thinning (the separable formation too) refuses nodes 2^64 apart: absdiff alone
        // separates the values there
        let thinning = sampler != Sampler::Chain;
        let nodecov = if thinning { 0.0 } else { -LIMIT };
        let mut model = compile(
            sampler,
            ModelInput::new(&formation, &[nodecov, -LIMIT]),
            ModelInput::new(&persistence, &[LIMIT, -LIMIT]),
            alternating(0.0, LIMIT),
        )
        .unwrap();
        let mut rng = Xoshiro256StarStar::seed_from_u64(1);
        for _ in 0..3 {
            model.step(&mut rng).unwrap();
        }
        let edges = model.network().edges();
        assert!(!edges.is_empty(), "{sampler:?}");
        assert!(
            edges
                .iter()
                .all(|d| d.low() % 2 == d.high() % 2 && (thinning || d.low() % 2 == 0)),
            "{sampler:?}"
        );
    }
}

#[test]
fn the_draw_by_types_draws_at_the_limits() {
    let groups = ModelSpec::new(
        vec![AttributeSpec::categorical("group", &["A", "B"])],
        vec![TermSpec::nodefactor("group")],
    );
    let codes = (0..N_NODES).map(|v| v % 2).collect();
    let columns = vec![("group".to_owned(), AttributeColumn::Codes(codes))];
    let coefs = [LIMIT, -LIMIT];
    let mut model = compile(
        Sampler::Exact(Draw::Types),
        ModelInput::new(&groups, &coefs),
        ModelInput::new(&groups, &coefs),
        columns,
    )
    .unwrap();
    model
        .step(&mut Xoshiro256StarStar::seed_from_u64(1))
        .unwrap();
    // every dyad of two A, none of two B
    let edges = model.network().edges();
    let n_both_a = edges
        .iter()
        .filter(|d| d.low() % 2 == 0 && d.high() % 2 == 0)
        .count();
    assert_eq!(n_both_a, 120);
    assert!(edges.iter().all(|d| d.low() % 2 == 0 || d.high() % 2 == 0));
}

/// Thinning still refuses a rate it cannot draw, with the network as it was.
#[test]
fn a_rate_too_large_at_the_limits_is_refused_by_thinning() {
    let spec = numeric(vec![TermSpec::absdiff("x", 4.0)]);
    let mut model = compile(
        Sampler::Exact(Draw::Thinning),
        ModelInput::new(&spec, &[LIMIT]),
        ModelInput::new(&spec, &[LIMIT]),
        alternating(0.0, LIMIT),
    )
    .unwrap();
    let before = model.network().edges().to_vec();
    let step = model.step(&mut Xoshiro256StarStar::seed_from_u64(1));
    assert!(matches!(step, Err(Error::Unsupported(_))));
    assert_eq!(model.network().edges(), &before[..]);
}

/// Flows of `absdiff` at 2^128 an edge have finite means and variances, and are
/// tested like any other.
#[test]
fn calibration_at_the_limits_is_finite() {
    let formation = numeric(vec![
        TermSpec::Edges,
        TermSpec::nodecov("x"),
        TermSpec::absdiff("x", 4.0),
        TermSpec::Concurrent,
    ]);
    let persistence = numeric(vec![TermSpec::Edges, TermSpec::absdiff("x", 4.0)]);
    for sampler in [Sampler::Chain, Sampler::Separable] {
        let model = compile(
            sampler,
            ModelInput::new(&formation, &[-3.0, 0.0, 0.0, 0.0]),
            ModelInput::new(&persistence, &[1.0, 0.0]),
            alternating(0.0, LIMIT),
        )
        .unwrap();
        let calibration = Calibration {
            ladder: vec![1.0, 4.0],
            reference: 8.0,
            replicates: 400,
            margin: 0.5,
            ..Calibration::default()
        };
        let report = model
            .calibrate(&calibration, &mut Xoshiro256StarStar::seed_from_u64(2))
            .unwrap();
        for flow in &report.flows {
            assert!(flow.mean.is_finite() && flow.sd.is_finite(), "{flow:?}");
        }
        let absdiff = &report.flows[2];
        assert!(absdiff.tested && absdiff.sd > 1e38, "{absdiff:?}");
        for candidate in &report.candidates {
            for k in 0..report.flows.len() {
                if report.flows[k].tested {
                    assert!(candidate.lower[k].is_finite() && candidate.upper[k].is_finite());
                }
            }
        }
    }
}

/// `edges + nodecov(x) + absdiff(x, 2)` with the values of x times `scale`,
/// and the coefficients of x divided to match.
fn rescaled(sampler: Sampler, scale: f64) -> CompiledStergm {
    let spec = numeric(vec![
        TermSpec::Edges,
        TermSpec::nodecov("x"),
        TermSpec::absdiff("x", 2.0),
    ]);
    let edges = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
    let mut rng = Xoshiro256StarStar::seed_from_u64(3);
    let values = (0..200)
        .map(|_| scale * (20.0 + 50.0 * rng.random::<f64>()))
        .collect();
    let control = Control {
        stop: StopControl::PerNode(4.0),
        sampler,
        ..Control::default()
    };
    CompiledStergm::new(
        ModelInput::new(&spec, &[-5.0, 0.01 / scale, -0.002 / (scale * scale)]),
        (sampler == Sampler::Chain).then_some(ModelInput::new(&edges, &[1.0])),
        200,
        vec![("x".to_owned(), AttributeColumn::Values(values))],
        [],
        control,
    )
    .unwrap()
}

/// Powers of two that take the values near the limit, and far below 1.
const SCALES: [f64; 2] = [33_554_432.0, 1.0 / 1_048_576.0];

#[test]
fn a_rescaled_attribute_gives_the_same_draws() {
    for sampler in [Sampler::Chain, Sampler::Exact(Draw::Thinning)] {
        for scale in SCALES {
            let (mut model, mut in_new_unit) = (rescaled(sampler, 1.0), rescaled(sampler, scale));
            let (mut a, mut b) = (
                Xoshiro256StarStar::seed_from_u64(4),
                Xoshiro256StarStar::seed_from_u64(4),
            );
            for _ in 0..3 {
                assert_eq!(
                    model.step(&mut a).unwrap(),
                    in_new_unit.step(&mut b).unwrap()
                );
                assert_eq!(model.network().edges(), in_new_unit.network().edges());
            }
            assert!(model.network().n_edges() > 20, "{sampler:?}");
        }
    }
}

#[test]
fn a_rescaled_attribute_gives_the_same_calibration() {
    let calibrate = |scale: f64| -> CalibrationReport {
        let mut model = rescaled(Sampler::Chain, scale);
        let mut rng = Xoshiro256StarStar::seed_from_u64(5);
        for _ in 0..10 {
            model.step(&mut rng).unwrap();
        }
        let calibration = Calibration {
            ladder: vec![0.5, 4.0, 8.0],
            reference: 16.0,
            replicates: 300,
            margin: 0.5,
            ..Calibration::default()
        };
        model.calibrate(&calibration, &mut rng).unwrap()
    };
    let report = calibrate(1.0);
    assert!(report.threshold.is_some(), "{report:?}");
    assert!(
        report
            .flows
            .iter()
            .any(|f| f.tested && f.statistic_index == 2)
    );
    for scale in SCALES {
        let new_report = calibrate(scale);
        assert_eq!(new_report.threshold, report.threshold);
        assert_eq!(new_report.per_node, report.per_node);
        // the flows of nodecov are in the new unit, those of absdiff in its square
        for (flow, new_flow) in report.flows.iter().zip(&new_report.flows) {
            let unit = [1.0, scale, scale * scale][flow.statistic_index];
            assert_eq!(new_flow.mean.to_bits(), (unit * flow.mean).to_bits());
            assert_eq!(
                (new_flow.tested, new_flow.needed),
                (flow.tested, flow.needed)
            );
        }
        for (candidate, new_candidate) in report.candidates.iter().zip(&new_report.candidates) {
            assert_eq!(new_candidate.equivalent, candidate.equivalent);
            assert_eq!(new_candidate.passes, candidate.passes);
        }
    }
}

//! The calibration's flows against the changes of the statistics, and its
//! decision on made-up replicates.

use crate::calibration::{
    Calibration, CalibrationReport, Candidate, FlowDirection, Moments, add_flows,
};
use crate::compile::term::{DegRange, Edges, Isolates, NodeMatch};
use crate::engine::proposals_of;
use crate::network::Network;
use crate::{Attributes, Dyad, Model};
use rand::{RngExt, SeedableRng};
use rand_xoshiro::Xoshiro256StarStar;

const CODES: [u32; 6] = [0, 0, 0, 1, 1, 1];

/// edges, nodematch(a, diff = TRUE) (2), concurrent and isolates of `y`, by
/// counting.
fn stats(y: &Network) -> [f64; 5] {
    let mut degree = [0u32; 6];
    let mut out = [0.0; 5];
    for &d in y.edges() {
        out[0] += 1.0;
        let (i, j) = (d.low() as usize, d.high() as usize);
        if CODES[i] == CODES[j] {
            out[1 + CODES[i] as usize] += 1.0;
        }
        degree[i] += 1;
        degree[j] += 1;
    }
    out[3] = degree.iter().filter(|&&k| k >= 2).count() as f64;
    out[4] = degree.iter().filter(|&&k| k == 0).count() as f64;
    out
}

fn network(edges: &[(u32, u32)]) -> Network {
    let mut y = Network::from_edges(6, edges.iter().map(|&e| Dyad::from(e)));
    y.track_degrees();
    y
}

#[test]
fn flows_are_the_changes_of_the_statistics() {
    let mut attributes = Attributes::new(6);
    let a = attributes
        .insert_categorical("a", 2, CODES.to_vec())
        .unwrap();
    let model = Model::new()
        .with(Edges)
        .with(NodeMatch::diff(a))
        .with(DegRange::concurrent())
        .with(Isolates);
    // formed 0-2, 4-5, 2-5; dissolved 1-2, 3-4; kept 0-1
    let y0 = network(&[(0, 1), (1, 2), (3, 4)]);
    let y1 = network(&[(0, 1), (0, 2), (4, 5), (2, 5)]);
    let union = network(&[(0, 1), (1, 2), (3, 4), (0, 2), (4, 5), (2, 5)]);
    let both = network(&[(0, 1)]);
    let mut out = vec![0.0; 10];
    add_flows((&model, 5), (&model, 5), &attributes, &y0, &y1, &mut out);
    let (s0, su, sb) = (stats(&y0), stats(&union), stats(&both));
    let formed: Vec<f64> = (0..5).map(|k| su[k] - s0[k]).collect();
    let dissolved: Vec<f64> = (0..5).map(|k| s0[k] - sb[k]).collect();
    assert_eq!(out[..5], formed);
    assert_eq!(out[5..], dissolved);
    assert_eq!(formed, [3.0, 1.0, 1.0, 4.0, -1.0]);
}

/// `n` replicates alternating between `mean - sd` and `mean + sd`, for each
/// flow.
fn replicates(n: u32, flows: &[(f64, f64)]) -> Moments {
    let mut m = Moments::new(flows.len());
    for r in 0..n {
        m.add(&row(r, flows));
    }
    m
}

fn row(r: u32, flows: &[(f64, f64)]) -> Vec<f64> {
    let sign = if r % 2 == 0 { -1.0 } else { 1.0 };
    flows.iter().map(|&(mean, sd)| mean + sign * sd).collect()
}

/// The differences within each replicate of `candidate` with `reference`
/// (both from [`replicates`], so in phase: their sds differ by `noise`'s
/// amount when the candidate's sd is the reference's plus `noise`).
fn differences(n: u32, candidate: &[(f64, f64)], reference: &[(f64, f64)]) -> Moments {
    let mut m = Moments::new(candidate.len());
    for r in 0..n {
        let (c, f) = (row(r, candidate), row(r, reference));
        m.add(&c.iter().zip(&f).map(|(a, b)| a - b).collect::<Vec<_>>());
    }
    m
}

#[test]
fn the_decision_rests_on_the_tested_flows() {
    let calibration = Calibration {
        ladder: vec![0.25, 0.5, 1.0, 2.0],
        replicates: 1_000,
        safety: 1.0,
        ..Calibration::default()
    };
    let n = calibration.replicates;
    // a flow of mean 100 resolved at a 5% margin; one too noisy to resolve
    // (its mean 1, its sd 10); one always 0
    let reference_flows = [(100.0, 10.0), (1.0, 10.0), (0.0, 0.0)];
    let reference = replicates(n, &reference_flows);
    // candidates whose sd is 12 against the reference's 10 on the main flow:
    // their differences within a replicate have sd 2
    let flows = |main: f64, rare: f64| {
        let c = [(main, 12.0), (rare, 10.0), (0.0, 0.0)];
        (replicates(n, &c), differences(n, &c, &reference_flows))
    };
    let readings = calibration.readings(1_000);
    let decide = |candidates: &[(Moments, Moments)]| {
        let (c, d): (Vec<_>, Vec<_>) = candidates.iter().cloned().unzip();
        calibration.report(3, false, &reference, &readings, &c, &d)
    };
    // 0.25 and 0.5 fail; the noisy flow is far off at 1 but untested
    let candidates = [
        flows(80.0, 1.0),
        flows(90.0, 1.0),
        flows(100.5, 3.0),
        flows(99.8, 1.0),
    ];
    let report = decide(&candidates);
    assert_eq!(
        report.flows.iter().map(|f| f.tested).collect::<Vec<_>>(),
        [true, false, false]
    );
    assert_eq!(report.flows[2].needed, None);
    let needed = report.flows[1].needed.unwrap();
    assert!(needed > u64::from(n), "{needed}");
    assert_eq!(
        report
            .candidates
            .iter()
            .map(|c| c.passes)
            .collect::<Vec<_>>(),
        [false, false, true, true]
    );
    assert!(!report.candidates[2].equivalent[1]);
    assert!(report.candidates[0].lower[2].is_nan());
    assert_eq!(report.threshold, Some(1.0));

    // a failure above what the threshold recommends does not move it
    let candidates = [
        flows(80.0, 1.0),
        flows(100.0, 1.0),
        flows(105.0, 1.0),
        flows(100.0, 1.0),
    ];
    let report = decide(&candidates);
    assert_eq!(
        report
            .candidates
            .iter()
            .map(|c| c.passes)
            .collect::<Vec<_>>(),
        [false, true, false, true]
    );
    assert_eq!(report.threshold, Some(0.5));
    // none passes: no threshold
    let candidates = [
        flows(80.0, 1.0),
        flows(85.0, 1.0),
        flows(90.0, 1.0),
        flows(93.0, 1.0),
    ];
    assert_eq!(decide(&candidates).threshold, None);
    // -4.6% passes with the paired interval (+-0.1%); that of independent steps
    // (+-0.8%) would cross the margin
    let candidates = [flows(95.4, 1.0)];
    let one = Calibration {
        ladder: vec![0.25],
        ..calibration.clone()
    };
    let (c, d): (Vec<_>, Vec<_>) = candidates.iter().cloned().unzip();
    let paired = one.report(3, false, &reference, &one.readings(1_000), &c, &d);
    assert!(paired.candidates[0].passes);
    assert!(
        (paired.candidates[0].upper[0] - paired.candidates[0].lower[0]) < 0.003,
        "{paired:?}"
    );
    // no flow resolved: no threshold
    let few = Calibration {
        replicates: 4,
        ..calibration.clone()
    };
    let reference = replicates(4, &[(100.0, 10.0), (1.0, 10.0), (0.0, 0.0)]);
    let candidates: Vec<Moments> = (0..4).map(|_| reference.clone()).collect();
    let zero: Vec<Moments> = (0..4).map(|_| replicates(4, &[(0.0, 0.0); 3])).collect();
    let report = few.report(3, false, &reference, &readings, &candidates, &zero);
    assert!(report.flows.iter().all(|f| !f.tested));
    assert_eq!(report.threshold, None);
}

/// Shared flows (the separable step's dissolutions) are reported, never
/// tested: the decision rests on the others, and with none no candidate passes.
#[test]
fn shared_flows_never_decide() {
    let calibration = Calibration {
        ladder: vec![0.25, 0.5],
        replicates: 1_000,
        safety: 1.0,
        ..Calibration::default()
    };
    let n = calibration.replicates;
    let reference_flows = [(100.0, 10.0), (1.0, 10.0), (0.0, 0.0)];
    let reference = replicates(n, &reference_flows);
    let c = [(100.0, 12.0), (1.0, 10.0), (0.0, 0.0)];
    let candidates = vec![replicates(n, &c); 2];
    let differences = vec![differences(n, &c, &reference_flows); 2];
    let readings = calibration.readings(1_000);
    let report = calibration.report(1, true, &reference, &readings, &candidates, &differences);
    let flow_statistics: Vec<(FlowDirection, usize)> = report
        .flows
        .iter()
        .map(|f| (f.direction, f.statistic_index))
        .collect();
    assert_eq!(
        flow_statistics,
        [
            (FlowDirection::Formation, 0),
            (FlowDirection::Dissolution, 0),
            (FlowDirection::Dissolution, 1)
        ]
    );
    assert!(report.flows[0].tested && report.candidates[0].passes);
    assert_eq!(report.threshold, Some(0.25));
    let report = calibration.report(0, true, &reference, &readings, &candidates, &differences);
    assert!(report.flows.iter().all(|f| !f.tested));
    assert!(report.candidates[0].equivalent[0]);
    assert!(report.candidates.iter().all(|c| !c.passes));
    assert_eq!((report.threshold, report.per_node), (None, None));
}

/// The report on `n_nodes` nodes when the numbers read pass or fail as `passes`
/// says, on one flow.
fn report_when(calibration: &Calibration, n_nodes: u32, passes: &[bool]) -> CalibrationReport {
    let n_replicates = calibration.replicates;
    let readings = calibration.readings(n_nodes);
    assert_eq!(
        passes.len(),
        readings.numbers.len(),
        "{:?}",
        readings.numbers
    );
    let reference = replicates(n_replicates, &[(100.0, 10.0)]);
    let (moments, differences_of): (Vec<_>, Vec<_>) = passes
        .iter()
        .map(|&pass| {
            let flows = [(if pass { 100.0 } else { 80.0 }, 10.0)];
            let paired = differences(n_replicates, &flows, &[(100.0, 10.0)]);
            (replicates(n_replicates, &flows), paired)
        })
        .unzip();
    calibration.report(1, false, &reference, &readings, &moments, &differences_of)
}

fn decision(calibration: &Calibration, passes: &[bool]) -> (Option<f64>, Option<f64>) {
    let report = report_when(calibration, 1_000, passes);
    (report.threshold, report.per_node)
}

/// Retests `report`'s failures above the initial recommendation, each passing
/// there as `passes` says in turn: the numbers retested.
fn retest(
    calibration: &Calibration,
    n_nodes: u32,
    report: &mut CalibrationReport,
    mut passes: impl FnMut() -> bool,
) -> Vec<f64> {
    let recommendations = calibration.readings(n_nodes).recommendations;
    let mut retested = Vec::new();
    report.retest(&recommendations, |numbers| {
        retested = numbers.to_vec();
        let n_replicates = calibration.replicates;
        let reference = replicates(n_replicates, &[(100.0, 10.0)]);
        let (moments, differences_of): (Vec<_>, Vec<_>) = numbers
            .iter()
            .map(|_| {
                let flows = [(if passes() { 100.0 } else { 80.0 }, 10.0)];
                let paired = differences(n_replicates, &flows, &[(100.0, 10.0)]);
                (replicates(n_replicates, &flows), paired)
            })
            .unzip();
        let (_, rows) =
            calibration.compare(1, false, &reference, numbers, &moments, &differences_of);
        rows
    });
    retested
}

/// A calibration of a doubling ladder, which reads 0.125 to 8.
fn doubling() -> Calibration {
    Calibration {
        ladder: vec![0.125, 0.25, 0.5, 1.0, 2.0, 4.0],
        ..Calibration::default()
    }
}

#[test]
fn the_default_ladder_reads_every_eighth_to_4_and_every_quarter_to_8() {
    let numbers = Calibration::default().readings(1_000).numbers;
    let eighths = (1..=32).map(|k| f64::from(k) / 8.0);
    let quarters = (17..=32).map(|k| f64::from(k) / 4.0);
    assert_eq!(numbers, eighths.chain(quarters).collect::<Vec<_>>());
}

#[test]
fn every_number_up_to_the_recommendation_passes() {
    let calibration = doubling();
    let decide = |passes: [bool; 7]| decision(&calibration, &passes);
    let (pass, fail) = (true, false);
    assert_eq!(
        decide([fail, fail, fail, fail, fail, pass, pass]),
        (Some(4.0), Some(8.0))
    );
    // the range includes the product: 8 fails 4
    assert_eq!(
        decide([fail, fail, fail, fail, fail, pass, fail]),
        (None, None)
    );
    // a failure above the range does not matter
    assert_eq!(
        decide([fail, fail, pass, pass, fail, pass, pass]),
        (Some(0.5), Some(1.0))
    );
    // one inside it moves the threshold up
    assert_eq!(
        decide([fail, fail, pass, fail, pass, pass, pass]),
        (Some(2.0), Some(4.0))
    );

    let small = Calibration {
        ladder: vec![0.5, 1.0, 2.0],
        reference: 4.0,
        safety: 1.5,
        ..Calibration::default()
    };
    assert_eq!(
        small.readings(1_000).numbers,
        [0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
    );
    assert_eq!(decision(&small, &[true; 6]), (Some(0.5), Some(0.75)));
    // 0.5 passes but not its product
    assert_eq!(
        decision(&small, &[pass, fail, pass, pass, pass, pass]),
        (Some(1.0), Some(1.5))
    );
}

#[test]
fn a_failure_above_the_recommendation_is_judged_on_a_second_set() {
    let calibration = doubling();
    let (pass, fail) = (true, false);
    let first = report_when(
        &calibration,
        1_000,
        &[fail, fail, pass, pass, fail, pass, fail],
    );
    assert_eq!((first.threshold, first.per_node), (Some(0.5), Some(1.0)));

    // both pass there, which counts, and the first set's results are kept
    let mut report = first.clone();
    assert_eq!(
        retest(&calibration, 1_000, &mut report, || pass),
        [2.0, 8.0]
    );
    assert_eq!((report.threshold, report.per_node), (Some(0.5), Some(1.0)));
    assert!(!report.candidates[4].passes);
    assert_eq!(report.candidates[4].passes_retest, Some(true));
    assert_eq!(report.products[0].passes_retest, Some(true));
    assert_eq!(report.candidates[0].passes_retest, None);

    // 2 fails again, 8 does not: the threshold is above 2, and with 8 passing
    // its range holds
    let mut report = first.clone();
    let mut second = [fail, pass].into_iter();
    retest(&calibration, 1_000, &mut report, || second.next().unwrap());
    assert_eq!((report.threshold, report.per_node), (Some(4.0), Some(8.0)));

    // 8 fails again, above every candidate
    let mut report = first.clone();
    let mut second = [pass, fail].into_iter();
    retest(&calibration, 1_000, &mut report, || second.next().unwrap());
    assert_eq!((report.threshold, report.per_node), (None, None));

    // nothing fails above: no second set
    let mut report = report_when(
        &calibration,
        1_000,
        &[fail, fail, pass, pass, pass, pass, pass],
    );
    assert_eq!(retest(&calibration, 1_000, &mut report, || pass), [0.0; 0]);
}

#[test]
fn a_retest_judges_the_flows_the_first_set_tested() {
    let calibration = doubling();
    let n_replicates = calibration.replicates;
    let readings = calibration.readings(1_000);
    let reference_flows = [(100.0, 10.0), (50.0, 1.0)];
    // 8 per node, the largest number, falls short on the second flow
    let mut flows = [reference_flows; 7];
    flows[6][1].0 = 40.0;
    let (moments, paired): (Vec<_>, Vec<_>) = flows
        .iter()
        .map(|f| {
            let paired = differences(n_replicates, f, &reference_flows);
            (replicates(n_replicates, f), paired)
        })
        .unzip();
    let reference = replicates(n_replicates, &reference_flows);
    let first = calibration.report(2, false, &reference, &readings, &moments, &paired);
    assert_eq!(first.per_node, Some(0.25));
    // on the second set that flow is too noisy to be tested on its own, or 0
    for (mean, sd) in [(1.0, 10.0), (0.0, 0.0)] {
        let second = [(100.0, 10.0), (mean, sd)];
        let short = [(100.0, 10.0), (mean / 2.0, sd)];
        let mut report = first.clone();
        report.retest(&readings.recommendations, |numbers| {
            let (flows, rows) = calibration.compare(
                2,
                false,
                &replicates(n_replicates, &second),
                numbers,
                &[replicates(n_replicates, &short)],
                &[differences(n_replicates, &short, &second)],
            );
            assert!(!flows[1].tested);
            rows
        });
        assert_eq!(report.products[0].passes_retest, Some(false));
        assert_eq!((report.threshold, report.per_node), (None, None));
    }
}

#[test]
fn a_product_above_the_reference_is_not_recommended() {
    let calibration = Calibration {
        ladder: vec![1.0, 2.0, 3.0],
        reference: 4.0,
        ..Calibration::default()
    };
    assert_eq!(calibration.validate(), Ok(()));
    let decide = |passes| decision(&calibration, passes);
    assert_eq!(decide(&[true, true, true]), (Some(1.0), Some(2.0)));
    assert_eq!(decide(&[false, true, true]), (Some(2.0), Some(4.0)));
    assert_eq!(decide(&[false, false, true]), (Some(3.0), None));
    // 4 per node is not read: the range of 2 runs to the last number
    assert_eq!(decide(&[false, true, false]), (None, None));
}

#[test]
fn a_product_equal_up_to_rounding_is_the_given_number() {
    // 0.1 * 3 is just above 0.3
    let ladder = Calibration {
        ladder: vec![0.1, 0.3],
        reference: 1.0,
        safety: 3.0,
        ..Calibration::default()
    };
    assert_eq!(ladder.readings(1_000).numbers, [0.1, 0.3, 0.3 * 3.0]);
    assert_eq!(decision(&ladder, &[true; 3]), (Some(0.1), Some(0.3)));
    let reference = Calibration {
        ladder: vec![0.1],
        reference: 0.3,
        safety: 3.0,
        ..Calibration::default()
    };
    assert_eq!(reference.readings(1_000).numbers, [0.1]);
    assert_eq!(decision(&reference, &[true]), (Some(0.1), Some(0.3)));
}

/// On many small ladders, close values included: the recommendation passed, in
/// either set, or makes the reference's proposals, as did every number from the
/// threshold to it, and no repeated failure lies above the threshold.
#[test]
fn a_recommendation_was_read_and_passed_or_counts_as_the_reference() {
    let values: Vec<f64> = [0.1_f64, 0.3, 0.5, 0.9, 1.25, 1.5, 2.5, 3.75]
        .iter()
        .flat_map(|x| [x.to_bits() - 1, x.to_bits(), x.to_bits() + 1])
        .map(f64::from_bits)
        .collect();
    let safeties = [
        1.0,
        1.0 + f64::EPSILON,
        1.5,
        2.0,
        3.0,
        3.000_000_001,
        f64::MAX,
    ];
    let mut rng = Xoshiro256StarStar::seed_from_u64(1);
    let mut recommended = 0;
    for _ in 0..20_000 {
        let mut ladder: Vec<f64> = (0..rng.random_range(1..=4))
            .map(|_| values[rng.random_range(0..values.len())])
            .collect();
        ladder.sort_by(f64::total_cmp);
        ladder.dedup();
        let calibration = Calibration {
            ladder,
            reference: values[rng.random_range(0..values.len())],
            safety: safeties[rng.random_range(0..safeties.len())],
            // enough to resolve the flow of `report_when`
            replicates: 200,
            ..Calibration::default()
        };
        let n_nodes = rng.random_range(2..=8);
        let count = |per_node| proposals_of(per_node, n_nodes);
        let reference_count = count(calibration.reference);
        // the settings `calibrate` accepts
        if calibration.validate().is_err()
            || calibration
                .ladder
                .iter()
                .any(|&c| count(c) == reference_count)
        {
            continue;
        }
        let passes: Vec<bool> = (0..calibration.readings(n_nodes).numbers.len())
            .map(|_| rng.random_bool(0.8))
            .collect();
        let mut report = report_when(&calibration, n_nodes, &passes);
        retest(&calibration, n_nodes, &mut report, || rng.random_bool(0.5));
        let (Some(threshold), Some(per_node)) = (report.threshold, report.per_node) else {
            continue;
        };
        recommended += 1;
        let rows: Vec<&Candidate> = report.candidates.iter().chain(&report.products).collect();
        let passed_a_set = |c: &Candidate| c.passes || c.passes_retest == Some(true);
        assert!(
            per_node >= threshold
                && (rows.iter().any(|c| c.per_node.total_cmp(&per_node).is_eq())
                    || count(per_node) == reference_count)
                && rows
                    .iter()
                    .filter(|c| threshold <= c.per_node && c.per_node <= per_node)
                    .all(|c| passed_a_set(c))
                && rows
                    .iter()
                    .all(|c| c.passes_retest != Some(false) || c.per_node < threshold),
            "{calibration:?} on {n_nodes} nodes: {report:?}"
        );
    }
    assert!(recommended > 1_000, "{recommended}");
}

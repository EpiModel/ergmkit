//! Every sampler against the exact distribution of a step, on 4 nodes: the 64
//! networks are enumerated here, from the terms' definitions, and a chi-square
//! test compares the steps' outcomes with them. Both sides have mixed
//! attributes, and persistence may be dyad-dependent.

use ergmkit::{
    AttributeColumn, AttributeSpec, CompiledStergm, Control, Draw, Dyad, ModelInput, ModelSpec,
    Sampler, StopControl, TermSpec,
};
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

const DYADS: [(u32, u32); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const GROUP: [u32; 4] = [0, 1, 2, 0];
const SCORE: [f64; 4] = [0.3, -1.2, 2.0, 0.7];
/// The networks the steps start from: bit k is set if `DYADS[k]` is an edge.
const STARTS: [u32; 5] = [0, 0b00_1011, 0b11_0110, 0b11_1111, 0b10_0000];
const DRAWS: u32 = 20_000;

/// What a side of the model has beside `edges`, `nodefactor(group)`,
/// `nodematch(group)` and `nodemix(group)`.
#[derive(Clone, Copy)]
struct ExtraTerms {
    /// `nodecov(score)` and `absdiff(score)`.
    numeric: bool,
    /// `concurrent` and `isolates`.
    dyad_dependent: bool,
}

const CATEGORICAL: ExtraTerms = ExtraTerms {
    numeric: false,
    dyad_dependent: false,
};
const INDEPENDENT: ExtraTerms = ExtraTerms {
    numeric: true,
    dyad_dependent: false,
};
const DEPENDENT: ExtraTerms = ExtraTerms {
    numeric: true,
    dyad_dependent: true,
};

/// The coefficients of the statistics of [`stats`].
type Theta = [f64; 15];
// on each side, dyads whose attributes differ have different log-odds
const FORMATION_THETA: Theta = [
    -0.7, 0.0, 0.5, -0.4, 0.6, 0.1, -0.5, 0.3, 1.6, 1.6, 0.25, 0.2, -0.7, -0.8, 0.5,
];
const PERSISTENCE_THETA: Theta = [
    0.9, 0.2, -0.3, 0.0, 0.4, 0.2, 0.1, -0.4, 0.3, -0.2, -0.1, -0.25, 0.75, -0.6, -0.7,
];

fn is_edge(y: u32, k: usize) -> bool {
    y >> k & 1 == 1
}

fn dyad(k: usize) -> Dyad {
    Dyad::from(DYADS[k])
}

/// edges, nodefactor (3), nodematch, nodemix (6), nodecov, absdiff,
/// concurrent, isolates
fn stats(y: u32) -> [f64; 15] {
    let mut g = [0.0; 15];
    let mut degrees = [0; 4];
    for (k, &(i, j)) in DYADS.iter().enumerate() {
        if !is_edge(y, k) {
            continue;
        }
        let (i, j) = (i as usize, j as usize);
        degrees[i] += 1;
        degrees[j] += 1;
        let low = GROUP[i].min(GROUP[j]) as usize;
        let high = GROUP[i].max(GROUP[j]) as usize;
        g[0] += 1.0;
        g[1 + low] += 1.0;
        g[1 + high] += 1.0;
        g[4] += f64::from(low == high);
        g[5 + high * (high + 1) / 2 + low] += 1.0;
        g[11] += SCORE[i] + SCORE[j];
        g[12] += (SCORE[i] - SCORE[j]).abs();
    }
    g[13] = degrees.iter().filter(|&&d| d >= 2).count() as f64;
    g[14] = degrees.iter().filter(|&&d| d == 0).count() as f64;
    g
}

/// The spec of a side, and the coefficients of `theta` it takes.
fn spec_and_coefs(theta: &Theta, extra: ExtraTerms) -> (ModelSpec, Vec<f64>) {
    let mut attributes = vec![AttributeSpec::categorical("group", &["A", "B", "C"])];
    let mut terms = vec![
        TermSpec::Edges,
        TermSpec::nodefactor("group"),
        TermSpec::nodematch("group"),
        TermSpec::nodemix("group"),
    ];
    let mut coefs = theta[..11].to_vec();
    if extra.numeric {
        attributes.push(AttributeSpec::numeric("score"));
        terms.extend([TermSpec::nodecov("score"), TermSpec::absdiff("score", 1.0)]);
        coefs.extend(&theta[11..13]);
    }
    if extra.dyad_dependent {
        terms.extend([TermSpec::Concurrent, TermSpec::Isolates]);
        coefs.extend(&theta[13..]);
    }
    (ModelSpec::new(attributes, terms), coefs)
}

/// theta . g(y), over the statistics `extra` has.
fn log_weight(theta: &Theta, extra: ExtraTerms, y: u32) -> f64 {
    let has = |k| k < 11 || (k < 13 && extra.numeric) || (k >= 13 && extra.dyad_dependent);
    let g = stats(y);
    (0..15).filter(|&k| has(k)).map(|k| theta[k] * g[k]).sum()
}

/// Steps from every start in [`STARTS`] against their exact distribution.
fn check(
    sampler: Sampler,
    discordance_fraction: f64,
    formation: ExtraTerms,
    persistence: Option<ExtraTerms>,
) {
    let (formation_spec, formation_coefs) = spec_and_coefs(&FORMATION_THETA, formation);
    let persistence_model = persistence.map(|extra| spec_and_coefs(&PERSISTENCE_THETA, extra));
    let mut columns = vec![("group".to_owned(), AttributeColumn::Codes(GROUP.to_vec()))];
    if formation.numeric {
        columns.push(("score".to_owned(), AttributeColumn::Values(SCORE.to_vec())));
    }
    let mut rng = Xoshiro256StarStar::seed_from_u64(20_261_228);
    for y0 in STARTS {
        let model = CompiledStergm::new(
            ModelInput::new(&formation_spec, &formation_coefs),
            persistence_model
                .as_ref()
                .map(|(spec, coefs)| ModelInput::new(spec, coefs)),
            4,
            columns.clone(),
            (0..6).filter(|&k| is_edge(y0, k)).map(dyad),
            Control {
                sampler,
                discordance_fraction,
                stop: StopControl::Fixed(150),
            },
        )
        .unwrap();
        let weights: Vec<f64> = (0..64)
            .map(|y| match persistence {
                Some(extra) => {
                    log_weight(&FORMATION_THETA, formation, y | y0)
                        + log_weight(&PERSISTENCE_THETA, extra, y & y0)
                }
                None => log_weight(&FORMATION_THETA, formation, y),
            })
            .map(f64::exp)
            .collect();
        let mut counts = [0u32; 64];
        for _ in 0..DRAWS {
            let mut stepped = model.clone();
            stepped.step(&mut rng).unwrap();
            let y: usize = (0..6)
                .filter(|&k| stepped.network().contains(dyad(k)))
                .map(|k| 1 << k)
                .sum();
            counts[y] += 1;
        }
        let normal_score = chi2_normal_score(&counts, &weights);
        assert!(
            normal_score < 4.0,
            "{sampler:?} from {y0:#08b}: a normal score of {normal_score:.1}"
        );
    }
}

/// The chi-square statistic of `counts` against `weights`, as a normal score
/// (Wilson and Hilferty). The networks expected less than 5 times are pooled.
fn chi2_normal_score(counts: &[u32], weights: &[f64]) -> f64 {
    let total: f64 = weights.iter().sum();
    let (mut chi2, mut cells) = (0.0, 0);
    let (mut rare_count, mut rare_expected) = (0.0, 0.0);
    let mut add = |count: f64, expected: f64| {
        chi2 += (count - expected).powi(2) / expected;
        cells += 1;
    };
    for (&count, &weight) in counts.iter().zip(weights) {
        let (count, expected) = (f64::from(count), f64::from(DRAWS) * weight / total);
        if expected < 5.0 {
            rare_count += count;
            rare_expected += expected;
        } else {
            add(count, expected);
        }
    }
    if rare_expected > 0.0 {
        add(rare_count, rare_expected);
    }
    let degrees_of_freedom = f64::from(cells - 1);
    let variance = 2.0 / (9.0 * degrees_of_freedom);
    ((chi2 / degrees_of_freedom).cbrt() - (1.0 - variance)) / variance.sqrt()
}

#[test]
fn chain_with_dyad_dependent_persistence() {
    for discordance_fraction in [0.0, 0.5] {
        check(
            Sampler::Chain,
            discordance_fraction,
            DEPENDENT,
            Some(DEPENDENT),
        );
    }
}

#[test]
fn chain_with_dyad_independent_persistence() {
    check(Sampler::Chain, 0.9, DEPENDENT, Some(INDEPENDENT));
}

#[test]
fn chain_without_persistence() {
    for discordance_fraction in [0.0, 0.5] {
        check(Sampler::Chain, discordance_fraction, DEPENDENT, None);
    }
}

#[test]
fn separable_step_with_attributes_on_both_sides() {
    for formation in [DEPENDENT, INDEPENDENT] {
        check(Sampler::Separable, 0.5, formation, Some(INDEPENDENT));
    }
}

#[test]
fn exact_draws() {
    check(Sampler::Exact(Draw::Thinning), 0.5, INDEPENDENT, None);
    check(Sampler::Exact(Draw::Types), 0.5, CATEGORICAL, None);
}

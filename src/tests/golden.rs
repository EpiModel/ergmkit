//! Regression tests: reference chains, as recorded digests.
//!
//! From fixed seeds and inputs: STERGM steps of three networks with the edges coefficient moving and nodes
//! deleted and added, and exact draws through every path of the hazard cache. Each test folds into a digest
//! the MH proposal counts and the edges, in storage order, after every step or draw. A change to any draw,
//! any floating-point operation that decides an acceptance, or the order of the edge array changes the
//! digest, so a refactor meant to leave the chains alone is checked by equality. The digests show that
//! nothing changed, not that the chains are right: the distribution and thinning tests check that. The main
//! and casual chains were also checked draw for draw against an independent reference implementation when
//! first recorded.
//!
//! The digests are recorded on Linux x86-64, and the tests are ignored elsewhere: std's `exp`, `ln` and
//! `powf` call the platform's math library, which may differ in the last bits, and one flipped acceptance
//! changes the rest of the chain.
//!
//! A change that alters the chains is allowed when it is meant and the statistical tests pass. Its author
//! records the new digests (a test fails with the digest it got) and notes the change in `CHANGELOG.md`.
//! `tests/compiled.rs` carries a copy of the digest helper and three of the digests (it gets them from
//! specs, through the public API): a meant change updates both files.

use super::{StepFresh, surviving_edges, tergm};
use crate::engine::DiscordTnt;
use crate::engine::dyadindep::DrawCache;
use crate::{
    Attributes, Coefs, Draw, Dyad, DynamicNetwork, EtaParts, Model, StergmModel, TergmControl,
};
use rand::RngExt;
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

/// The models of the scenarios: an EpiModel HIV model's three networks (main,
/// casual and one-off partnerships).
mod emhiv {
    use crate::compile::term::{DegRange, Edges, NodeFactor, NodeMatch};
    use crate::{Attributes, Error, Model, StergmModel};

    /// Main and casual: `~ edges + nodematch("age.grp", diff = TRUE) +
    /// nodefactor("age.grp") + nodematch("race") + nodefactor("race") +
    /// nodefactor(<degree attribute>) + concurrent + degrange(from = <from>) +
    /// nodematch("role.class", diff = TRUE)`.
    fn ongoing(attributes: &Attributes, degree_attribute: &str, from: u32) -> Result<Model, Error> {
        let age = attributes.get_categorical("age.grp")?;
        let race = attributes.get_categorical("race")?;
        let degree = attributes.get_categorical(degree_attribute)?;
        let role = attributes.get_categorical("role.class")?;
        Ok(Model::new()
            .with(Edges)
            .with(NodeMatch::diff(age))
            .with(NodeFactor::new(age))
            .with(NodeMatch::new(race))
            .with(NodeFactor::new(race))
            .with(NodeFactor::new(degree))
            .with(DegRange::concurrent())
            .with(DegRange::at_least(from))
            .with(NodeMatch::diff(role)))
    }

    /// The main network's formation model: degree attribute `deg.casl`,
    /// `degrange(from = 3)`. 24 statistics.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn main_formation(attributes: &Attributes) -> Result<Model, Error> {
        ongoing(attributes, "deg.casl", 3)
    }

    /// The casual network's formation model: degree attribute `deg.main`,
    /// `degrange(from = 4)`. 23 statistics.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn casual_formation(attributes: &Attributes) -> Result<Model, Error> {
        ongoing(attributes, "deg.main", 4)
    }

    /// The one-off network's formation model: `~ edges + nodematch("age.grp") +
    /// nodefactor("age.grp") + nodematch("race") + nodefactor("race") +
    /// nodefactor("risk.grp") + nodefactor("deg.tot") + nodematch("role.class",
    /// diff = TRUE)`. 23 statistics, all dyad-independent.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn one_off_formation(attributes: &Attributes) -> Result<Model, Error> {
        let age = attributes.get_categorical("age.grp")?;
        let race = attributes.get_categorical("race")?;
        let role = attributes.get_categorical("role.class")?;
        Ok(Model::new()
            .with(Edges)
            .with(NodeMatch::new(age))
            .with(NodeFactor::new(age))
            .with(NodeMatch::new(race))
            .with(NodeFactor::new(race))
            .with(NodeFactor::new(attributes.get_categorical("risk.grp")?))
            .with(NodeFactor::new(attributes.get_categorical("deg.tot")?))
            .with(NodeMatch::diff(role)))
    }

    /// The dissolution model of main and casual, for `Persist()`:
    /// `~ offset(edges) + offset(nodematch("age.grp", diff = TRUE))`. 6
    /// statistics.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn agemix_persistence(attributes: &Attributes) -> Result<Model, Error> {
        let age = attributes.get_categorical("age.grp")?;
        Ok(Model::new().with(Edges).with(NodeMatch::diff(age)))
    }

    /// The main network's STERGM.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn main(attributes: &Attributes) -> Result<StergmModel, Error> {
        Ok(StergmModel {
            formation: main_formation(attributes)?,
            persistence: Some(agemix_persistence(attributes)?),
        })
    }

    /// The casual network's STERGM.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn casual(attributes: &Attributes) -> Result<StergmModel, Error> {
        Ok(StergmModel {
            formation: casual_formation(attributes)?,
            persistence: Some(agemix_persistence(attributes)?),
        })
    }

    /// The one-off network: duration 1, the formation model alone.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn one_off(attributes: &Attributes) -> Result<StergmModel, Error> {
        Ok(StergmModel {
            formation: one_off_formation(attributes)?,
            persistence: None,
        })
    }
}

/// FNV-1a over 64-bit words.
struct Digest(u64);

impl Digest {
    fn new() -> Self {
        Self(0xcbf2_9ce4_8422_2325)
    }

    fn word(&mut self, x: u64) {
        for byte in x.to_le_bytes() {
            self.0 ^= u64::from(byte);
            self.0 = self.0.wrapping_mul(0x0100_0000_01b3);
        }
    }

    fn edges(&mut self, dynamic_network: &DynamicNetwork) {
        self.word(dynamic_network.network().n_edges() as u64);
        for d in dynamic_network.network().edges() {
            let (i, j) = d.nodes();
            self.word(u64::from(i) << 32 | u64::from(j));
        }
    }
}

/// An exact draw by node types, with the hazards of `cache`: returns the
/// number of node types.
fn draw_types(
    dynamic_network: &mut DynamicNetwork,
    model: &Model,
    coefs: &Coefs,
    attributes: &Attributes,
    cache: &mut DrawCache,
    rng: &mut Xoshiro256StarStar,
) -> u64 {
    dynamic_network
        .draw_exact(
            model,
            &EtaParts::new(model, attributes, coefs),
            attributes,
            Draw::Types,
            cache,
            rng,
        )
        .unwrap()
}

const LEVELS: [(&str, u32); 7] = [
    ("age.grp", 5),
    ("race", 3),
    ("deg.casl", 4),
    ("deg.main", 3),
    ("role.class", 3),
    ("risk.grp", 5),
    ("deg.tot", 4),
];

/// Attribute codes of a population, kept in step with node deletions and
/// additions, and drawn with its own generator.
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

    fn attributes(&self) -> Attributes {
        let mut attributes = Attributes::new(self.n() as usize);
        for (&(name, levels), codes) in LEVELS.iter().zip(&self.codes) {
            attributes
                .insert_categorical(name, levels, codes.clone())
                .unwrap();
        }
        attributes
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

    fn redraw(&mut self, name: &str, rng: &mut Xoshiro256StarStar) {
        let k = LEVELS.iter().position(|&(n, _)| n == name).unwrap();
        for code in &mut self.codes[k] {
            *code = rng.random_range(0..LEVELS[k].1);
        }
    }
}

/// A network's model and coefficients.
struct Spec {
    name: &'static str,
    model: fn(&Attributes) -> Result<StergmModel, crate::Error>,
    formation_coefs: Vec<f64>,
    persistence_coefs: Option<Vec<f64>>,
    discordance_fraction: f64,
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

fn specs() -> Vec<Spec> {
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
    let mut one_off: Vec<f64> = (0..23).map(|_| 0.4 * (rng.random::<f64>() - 0.5)).collect();
    one_off[0] = -9.0;
    one_off[20] = f64::NEG_INFINITY;
    one_off[21] = f64::NEG_INFINITY;
    vec![
        Spec {
            name: "main",
            model: emhiv::main,
            formation_coefs: ongoing_coefs(24, 4, &mut rng),
            persistence_coefs: Some(persistence_coefs.clone()),
            discordance_fraction: 0.5,
        },
        Spec {
            name: "casual",
            model: emhiv::casual,
            formation_coefs: ongoing_coefs(23, 3, &mut rng),
            persistence_coefs: Some(persistence_coefs),
            discordance_fraction: 0.5,
        },
        Spec {
            name: "one-off",
            model: emhiv::one_off,
            formation_coefs: one_off,
            persistence_coefs: None,
            discordance_fraction: 0.0,
        },
    ]
}

/// The one-off formation coefficients of the exact draws.
fn one_off_values() -> Vec<f64> {
    let mut values = vec![0.0; 23];
    values[0] = -6.0;
    values[3] = 0.8; // nodematch("race")
    values[20] = f64::NEG_INFINITY;
    values
}

/// 24 time steps of each network, with the edges coefficient moving between
/// steps (like EpiModel's edges correction) and nodes deleted and added every
/// 4 steps.
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_arch = "x86_64")),
    ignore = "digests are recorded on Linux x86-64; other platforms may differ in the last bits"
)]
fn steps() {
    let expected = [
        ("main", 1151, 9_969_091_448_756_764_238),
        ("casual", 1812, 12_560_180_262_947_479_940),
        ("one-off", 170, 1_595_691_536_577_243_520),
    ];
    let control = TergmControl {
        min_proposals: 1_000,
        max_proposals: 30_000,
        pval: 0.2,
        add: 1.0,
    };
    let mut got = Vec::new();
    for (k, spec) in specs().into_iter().enumerate() {
        let mut pop = Population::new(2_000, 100 + k as u64);
        let mut dynamic_network = DynamicNetwork::new(pop.n(), []);
        let mut rng = Xoshiro256StarStar::seed_from_u64(1_000 + k as u64);
        let proposal = DiscordTnt::new(spec.discordance_fraction).unwrap();
        let mut stop = tergm(control);
        let mut formation_coefs = spec.formation_coefs.clone();
        let mut h = Digest::new();
        for t in 0..24 {
            if t > 0 && t % 4 == 0 {
                let ids = pop.churn(5, 7);
                let edges = surviving_edges(dynamic_network.network(), &ids);
                dynamic_network = DynamicNetwork::new(pop.n(), edges);
            }
            formation_coefs[0] += 0.01 * (f64::from(t % 5) - 2.0);
            let attributes = pop.attributes();
            let model = (spec.model)(&attributes).unwrap();
            let coefs = model
                .coefs(&formation_coefs, spec.persistence_coefs.as_deref())
                .unwrap();
            h.word(
                dynamic_network
                    .step(&model, &coefs, &attributes, &proposal, &mut stop, &mut rng)
                    .into(),
            );
            h.edges(&dynamic_network);
        }
        got.push((spec.name, dynamic_network.network().n_edges(), h.0));
    }
    assert_eq!(got, expected, "(network, edges, digest) = {got:?}");
}

/// Exact draws of the one-off model on one network, from 5 seeds.
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_arch = "x86_64")),
    ignore = "digests are recorded on Linux x86-64; other platforms may differ in the last bits"
)]
fn exact_draws() {
    let pop = Population::new(3_000, 5);
    let attributes = pop.attributes();
    let model = emhiv::one_off_formation(&attributes).unwrap();
    let coefs = Coefs::new(&model, &one_off_values()).unwrap();
    let mut dynamic_network = DynamicNetwork::new(pop.n(), [Dyad::new(0, 1)]);
    let mut cache = DrawCache::default();
    let mut h = Digest::new();
    for seed in 0..5 {
        let mut rng = Xoshiro256StarStar::seed_from_u64(seed);
        h.word(draw_types(
            &mut dynamic_network,
            &model,
            &coefs,
            &attributes,
            &mut cache,
            &mut rng,
        ));
        h.edges(&dynamic_network);
    }
    let got = (dynamic_network.network().n_edges(), h.0);
    assert_eq!(
        got,
        (15_636, 9_091_807_256_390_729_677),
        "(edges, digest) = {got:?}"
    );
}

/// Cached exact draws, through every path of the cache: the edges coefficient
/// moving and another coefficient changing (each a reset), the attributes
/// changing (deg.tot redrawn) and nodes deleted and added.
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_arch = "x86_64")),
    ignore = "digests are recorded on Linux x86-64; other platforms may differ in the last bits"
)]
fn cached_exact_draws() {
    let mut pop = Population::new(3_000, 9);
    let mut values = one_off_values();
    let mut dynamic_network = DynamicNetwork::new(pop.n(), []);
    let mut cache = DrawCache::default();
    let mut rng = Xoshiro256StarStar::seed_from_u64(3);
    let mut redraw = Xoshiro256StarStar::seed_from_u64(4);
    let mut h = Digest::new();
    for t in 0..12 {
        match t % 4 {
            1 => values[0] += 0.05,
            2 => values[5] += 0.1,
            3 => pop.redraw("deg.tot", &mut redraw),
            _ if t > 0 => {
                let ids = pop.churn(4, 6);
                let edges = surviving_edges(dynamic_network.network(), &ids);
                dynamic_network = DynamicNetwork::new(pop.n(), edges);
            }
            _ => {}
        }
        let attributes = pop.attributes();
        let model = emhiv::one_off_formation(&attributes).unwrap();
        let coefs = Coefs::new(&model, &values).unwrap();
        h.word(draw_types(
            &mut dynamic_network,
            &model,
            &coefs,
            &attributes,
            &mut cache,
            &mut rng,
        ));
        h.edges(&dynamic_network);
    }
    let got = (dynamic_network.network().n_edges(), h.0);
    assert_eq!(
        got,
        (19_824, 18_324_132_015_969_767_720),
        "(edges, digest) = {got:?}"
    );
}

/// A cache kept by the caller across networks rebuilt at every draw (the
/// EpiModel module), while coefficients, attributes and the population change.
#[test]
#[cfg_attr(
    not(all(target_os = "linux", target_arch = "x86_64")),
    ignore = "digests are recorded on Linux x86-64; other platforms may differ in the last bits"
)]
fn kept_cache_draws() {
    let mut pop = Population::new(3_000, 9);
    let mut values = one_off_values();
    let mut cache = DrawCache::default();
    let mut rng = Xoshiro256StarStar::seed_from_u64(5);
    let mut redraw = Xoshiro256StarStar::seed_from_u64(6);
    let mut h = Digest::new();
    let mut n_edges = 0;
    for t in 0..12 {
        match t % 3 {
            1 => values[0] += 0.05,
            2 => pop.redraw("deg.tot", &mut redraw),
            _ if t > 0 => {
                pop.churn(4, 6);
            }
            _ => {}
        }
        let attributes = pop.attributes();
        let model = emhiv::one_off_formation(&attributes).unwrap();
        let coefs = Coefs::new(&model, &values).unwrap();
        let mut dynamic_network = DynamicNetwork::new(pop.n(), []);
        h.word(draw_types(
            &mut dynamic_network,
            &model,
            &coefs,
            &attributes,
            &mut cache,
            &mut rng,
        ));
        h.edges(&dynamic_network);
        n_edges = dynamic_network.network().n_edges();
    }
    let got = (n_edges, h.0);
    assert_eq!(
        got,
        (18_661, 13_070_045_846_261_895_300),
        "(edges, digest) = {got:?}"
    );
}

/// The generator the digests are recorded with, `rand_xoshiro`'s
/// xoshiro256\*\* seeded by splitmix64, gives the reference stream: the first
/// three draws from seed 0 of the public-domain reference implementations
/// (<https://prng.di.unimi.it>). It does not depend on the platform, so when a
/// digest moves after a dependency update and this test still passes, the
/// generator is not the cause.
#[test]
fn the_generator_gives_the_reference_stream() {
    const SEED_ZERO: [u64; 3] = [
        0x99ec_5f36_cb75_f2b4,
        0xbf6e_1f78_4956_452a,
        0x1a5f_849d_4933_e6e0,
    ];
    let mut rng = Xoshiro256StarStar::seed_from_u64(0);
    let first: [u64; 3] = std::array::from_fn(|_| rand::Rng::next_u64(&mut rng));
    assert_eq!(first, SEED_ZERO);
}

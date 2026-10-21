//! The chains of the C engine, draw for draw, as recorded digests.
//!
//! These are the scenarios of epimodel-libergm's `rust/checks/tests/c_parity.rs`, which runs them in this
//! crate and in the C engine (libergm) from the same seeds and checks that both give the same number of MH
//! proposals per step and the same edges in the same storage order. Here the C side is replaced by a
//! digest of what both engines gave: the MH proposal counts and the edges, in storage order, after every
//! step or draw. A change to any draw, any floating-point operation that decides an acceptance, or the
//! order of the edge array changes the digest.
//!
//! If a change is meant to change the chains, rerun `c_parity.rs` (or check the new chains otherwise) before
//! recording new digests: a test fails with the digest it got.

use ergmkit::{
    Attributes, Coefs, DiscordTnt, DrawCache, Dyad, DynNet, Rng, StergmModel, TergmControl, TergmStop,
};

/// The models of the scenarios: EpiModelHIV-p's three networks, as
/// epimodel-libergm's `rust/emhiv` builds them (and its C engine's `emhiv_*`
/// models).
mod emhiv {
    use ergmkit::term::{DegRange, Edges, NodeFactor, NodeMatch};
    use ergmkit::{Attributes, Error, Model, StergmModel};

    /// Main and casual: `~ edges + nodematch("age.grp", diff = TRUE) +
    /// nodefactor("age.grp") + nodematch("race") + nodefactor("race") +
    /// nodefactor(<degree attribute>) + concurrent + degrange(from = <from>) +
    /// nodematch("role.class", diff = TRUE)`.
    fn ongoing(attrs: &Attributes, degree_attr: &str, from: u32) -> Result<Model, Error> {
        let age = attrs.get("age.grp")?;
        let race = attrs.get("race")?;
        let degree = attrs.get(degree_attr)?;
        let role = attrs.get("role.class")?;
        Ok(Model::new()
            .with(Edges)
            .with(NodeMatch::diff(age))
            .with(NodeFactor::new(age))
            .with(NodeMatch::new(race))
            .with(NodeFactor::new(race))
            .with(NodeFactor::new(degree))
            .with(DegRange::concurrent())
            .with(DegRange::from(from))
            .with(NodeMatch::diff(role)))
    }

    /// The main network's formation model: degree attribute `deg.casl`,
    /// `degrange(from = 3)`. 24 statistics.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn main_formation(attrs: &Attributes) -> Result<Model, Error> {
        ongoing(attrs, "deg.casl", 3)
    }

    /// The casual network's formation model: degree attribute `deg.main`,
    /// `degrange(from = 4)`. 23 statistics.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn casual_formation(attrs: &Attributes) -> Result<Model, Error> {
        ongoing(attrs, "deg.main", 4)
    }

    /// The one-off network's formation model: `~ edges + nodematch("age.grp") +
    /// nodefactor("age.grp") + nodematch("race") + nodefactor("race") +
    /// nodefactor("risk.grp") + nodefactor("deg.tot") + nodematch("role.class",
    /// diff = TRUE)`. 23 statistics, all dyad-independent.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn one_off_formation(attrs: &Attributes) -> Result<Model, Error> {
        let age = attrs.get("age.grp")?;
        let race = attrs.get("race")?;
        let role = attrs.get("role.class")?;
        Ok(Model::new()
            .with(Edges)
            .with(NodeMatch::new(age))
            .with(NodeFactor::new(age))
            .with(NodeMatch::new(race))
            .with(NodeFactor::new(race))
            .with(NodeFactor::new(attrs.get("risk.grp")?))
            .with(NodeFactor::new(attrs.get("deg.tot")?))
            .with(NodeMatch::diff(role)))
    }

    /// The dissolution model of main and casual, for `Persist()`:
    /// `~ offset(edges) + offset(nodematch("age.grp", diff = TRUE))`. 6
    /// statistics.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn agemix_persistence(attrs: &Attributes) -> Result<Model, Error> {
        let age = attrs.get("age.grp")?;
        Ok(Model::new().with(Edges).with(NodeMatch::diff(age)))
    }

    /// The main network's STERGM.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn main(attrs: &Attributes) -> Result<StergmModel, Error> {
        Ok(StergmModel { formation: main_formation(attrs)?, persistence: Some(agemix_persistence(attrs)?) })
    }

    /// The casual network's STERGM.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn casual(attrs: &Attributes) -> Result<StergmModel, Error> {
        Ok(StergmModel { formation: casual_formation(attrs)?, persistence: Some(agemix_persistence(attrs)?) })
    }

    /// The one-off network: duration 1, the formation model alone.
    ///
    /// # Errors
    ///
    /// If an attribute the model reads is missing.
    pub fn one_off(attrs: &Attributes) -> Result<StergmModel, Error> {
        Ok(StergmModel { formation: one_off_formation(attrs)?, persistence: None })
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

    fn edges(&mut self, dn: &DynNet) {
        self.word(dn.network().n_edges() as u64);
        for d in dn.network().edges() {
            let (i, j) = d.nodes();
            self.word(u64::from(i) << 32 | u64::from(j));
        }
    }
}

fn edges_of(dn: &DynNet) -> Vec<(u32, u32)> {
    dn.network().edges().iter().map(|d| d.nodes()).collect()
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
    rng: Rng,
}

impl Population {
    fn new(n: u32, seed: u64) -> Self {
        let mut rng = Rng::seed_from(seed);
        let codes = LEVELS.iter().map(|&(_, l)| (0..n).map(|_| rng.below(l)).collect()).collect();
        Self { codes, rng }
    }

    fn n(&self) -> u32 {
        self.codes[0].len() as u32
    }

    fn attributes(&self) -> Attributes {
        let mut attrs = Attributes::new(self.n() as usize);
        for (&(name, levels), codes) in LEVELS.iter().zip(&self.codes) {
            attrs.insert(name, levels, codes.clone()).unwrap();
        }
        attrs
    }

    /// Deletes `n_del` distinct nodes and adds `n_add`; returns the deleted ids.
    fn churn(&mut self, n_del: u32, n_add: u32) -> Vec<u32> {
        let mut ids = Vec::new();
        while ids.len() < n_del as usize {
            let id = self.rng.below(self.n());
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
            codes.extend((0..n_add).map(|_| self.rng.below(levels)));
        }
        ids
    }

    fn redraw(&mut self, name: &str, rng: &mut Rng) {
        let k = LEVELS.iter().position(|&(n, _)| n == name).unwrap();
        for code in &mut self.codes[k] {
            *code = rng.below(LEVELS[k].1);
        }
    }
}

/// A network's model and coefficients.
struct Spec {
    name: &'static str,
    model: fn(&Attributes) -> Result<StergmModel, ergmkit::Error>,
    form: Vec<f64>,
    pers: Option<Vec<f64>>,
    discordance_fraction: f64,
}

fn ongoing_coefs(n_stats: usize, degree_levels: usize, rng: &mut Rng) -> Vec<f64> {
    let mut coefs: Vec<f64> = (0..n_stats).map(|_| 0.4 * (rng.unif() - 0.5)).collect();
    coefs[0] = -8.0;
    let concurrent = 15 + degree_levels;
    coefs[concurrent] = -1.5;
    coefs[concurrent + 1] = f64::NEG_INFINITY; // degrange(from): a degree cap
    coefs[concurrent + 2] = f64::NEG_INFINITY; // two role classes cannot pair
    coefs[concurrent + 3] = f64::NEG_INFINITY;
    coefs
}

fn specs() -> Vec<Spec> {
    let mut rng = Rng::seed_from(7);
    let pers: Vec<f64> = (0..6).map(|i| if i == 0 { 3.5 } else { 0.5 * rng.unif() }).collect();
    let mut one_off: Vec<f64> = (0..23).map(|_| 0.4 * (rng.unif() - 0.5)).collect();
    one_off[0] = -9.0;
    one_off[20] = f64::NEG_INFINITY;
    one_off[21] = f64::NEG_INFINITY;
    vec![
        Spec {
            name: "main",
            model: emhiv::main,
            form: ongoing_coefs(24, 4, &mut rng),
            pers: Some(pers.clone()),
            discordance_fraction: 0.5,
        },
        Spec {
            name: "casual",
            model: emhiv::casual,
            form: ongoing_coefs(23, 3, &mut rng),
            pers: Some(pers),
            discordance_fraction: 0.5,
        },
        Spec { name: "one-off", model: emhiv::one_off, form: one_off, pers: None, discordance_fraction: 0.0 },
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
fn steps() {
    let expected = [
        ("main", 1151, 9_969_091_448_756_764_238),
        ("casual", 1812, 12_560_180_262_947_479_940),
        ("one-off", 177, 15_625_299_353_261_042_677),
    ];
    let control = TergmControl { min_steps: 1_000, max_steps: 30_000, pval: 0.2, add: 1.0 };
    let mut got = Vec::new();
    for (k, spec) in specs().into_iter().enumerate() {
        let mut pop = Population::new(2_000, 100 + k as u64);
        let mut dn = DynNet::new(pop.n(), []);
        let mut rng = Rng::seed_from(1_000 + k as u64);
        let proposal = DiscordTnt::new(spec.discordance_fraction).unwrap();
        let mut stop = TergmStop::new(control).unwrap();
        let mut form = spec.form.clone();
        let mut h = Digest::new();
        for t in 0..24 {
            if t > 0 && t % 4 == 0 {
                let ids = pop.churn(5, 7);
                dn.delete_nodes(&ids).unwrap();
                dn.add_nodes(7);
            }
            form[0] += 0.01 * (f64::from(t % 5) - 2.0);
            let attrs = pop.attributes();
            let model = (spec.model)(&attrs).unwrap();
            let coefs = model.coefs(&form, spec.pers.as_deref()).unwrap();
            h.word(dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng).into());
            h.edges(&dn);
        }
        got.push((spec.name, dn.network().n_edges(), h.0));
    }
    assert_eq!(got, expected, "(network, edges, digest) = {got:?}");
}

/// Exact draws of the one-off model on one network, from 5 seeds.
#[test]
fn exact_draws() {
    let pop = Population::new(3_000, 5);
    let attrs = pop.attributes();
    let model = emhiv::one_off_formation(&attrs).unwrap();
    let coefs = Coefs::new(&model, &one_off_values()).unwrap();
    let mut dn = DynNet::new(pop.n(), [Dyad::new(0, 1)]);
    let mut h = Digest::new();
    for seed in 0..5 {
        let mut rng = Rng::seed_from(seed);
        h.word(dn.draw_dyadindep(&model, &coefs, &attrs, &mut rng).unwrap().into());
        h.edges(&dn);
    }
    let got = (dn.network().n_edges(), h.0);
    assert_eq!(got, (15_705, 6_863_906_942_193_091_930), "(edges, digest) = {got:?}");
}

/// Cached exact draws, through every path of the cache: the edges coefficient
/// moving (shift), another coefficient changing (reset), the attributes
/// changing (deg.tot redrawn) and nodes deleted and added.
#[test]
fn cached_exact_draws() {
    let mut pop = Population::new(3_000, 9);
    let mut values = one_off_values();
    let mut dn = DynNet::new(pop.n(), []);
    let mut rng = Rng::seed_from(3);
    let mut redraw = Rng::seed_from(4);
    let mut h = Digest::new();
    for t in 0..12 {
        match t % 4 {
            1 => values[0] += 0.05,
            2 => values[5] += 0.1,
            3 => pop.redraw("deg.tot", &mut redraw),
            _ if t > 0 => {
                let ids = pop.churn(4, 6);
                dn.delete_nodes(&ids).unwrap();
                dn.add_nodes(6);
            }
            _ => {}
        }
        let attrs = pop.attributes();
        let model = emhiv::one_off_formation(&attrs).unwrap();
        let coefs = Coefs::new(&model, &values).unwrap();
        h.word(dn.draw_dyadindep(&model, &coefs, &attrs, &mut rng).unwrap().into());
        h.edges(&dn);
    }
    let got = (dn.network().n_edges(), h.0);
    assert_eq!(got, (19_821, 6_406_457_143_842_583_246), "(edges, digest) = {got:?}");
}

/// A cache kept by the caller across networks rebuilt at every draw (the
/// EpiModel module), while coefficients, attributes and the population change.
#[test]
fn kept_cache_draws() {
    let mut pop = Population::new(3_000, 9);
    let mut values = one_off_values();
    let mut cache = DrawCache::default();
    let mut rng = Rng::seed_from(5);
    let mut redraw = Rng::seed_from(6);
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
        let attrs = pop.attributes();
        let model = emhiv::one_off_formation(&attrs).unwrap();
        let coefs = Coefs::new(&model, &values).unwrap();
        let mut dn = DynNet::new(pop.n(), []);
        h.word(dn.draw_dyadindep_with(&model, &coefs, &attrs, &mut rng, &mut cache).unwrap().into());
        h.edges(&dn);
        n_edges = dn.network().n_edges();
    }
    let got = (n_edges, h.0);
    assert_eq!(got, (18_838, 15_078_566_081_462_017_957), "(edges, digest) = {got:?}");
}

/// A network kept between steps, as EpiModel's modules change it: nodes
/// deleted and added, the edges of some nodes removed (sexual cessation),
/// then `sync_edges` to the edited edgelist, then a step.
#[test]
fn kept_network_steps() {
    let control = TergmControl { min_steps: 1_000, max_steps: 30_000, pval: 0.2, add: 1.0 };
    let spec = specs().swap_remove(0); // main
    let mut pop = Population::new(2_000, 21);
    let mut dn = DynNet::new(pop.n(), []);
    let mut rng = Rng::seed_from(5);
    let mut edit = Rng::seed_from(6);
    let proposal = DiscordTnt::new(spec.discordance_fraction).unwrap();
    let mut stop = TergmStop::new(control).unwrap();
    let mut h = Digest::new();
    for t in 0..16 {
        if t > 0 {
            let ids = pop.churn(3, 4);
            dn.delete_nodes(&ids).unwrap();
            dn.add_nodes(4);
            // another module's edits: the edges of 20 nodes go, and the
            // edgelist comes back sorted
            let gone: Vec<u32> = (0..20).map(|_| edit.below(pop.n())).collect();
            let mut el: Vec<(u32, u32)> =
                edges_of(&dn).into_iter().filter(|(i, j)| !gone.contains(i) && !gone.contains(j)).collect();
            el.sort_unstable();
            let target: Vec<Dyad> = el.iter().map(|&e| Dyad::from(e)).collect();
            let (removed, added) = dn.sync_edges(&target);
            assert_eq!(added, 0);
            h.word(removed as u64);
            h.edges(&dn);
        }
        let attrs = pop.attributes();
        let model = (spec.model)(&attrs).unwrap();
        let coefs = model.coefs(&spec.form, spec.pers.as_deref()).unwrap();
        h.word(dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng).into());
        h.edges(&dn);
    }
    let got = (dn.network().n_edges(), h.0);
    assert_eq!(got, (1_021, 949_309_563_336_906_835), "(edges, digest) = {got:?}");
}

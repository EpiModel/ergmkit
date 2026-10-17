//! The Rust port against the C engine, draw for draw: from the same seed and
//! inputs, the same random numbers, the same number of MH proposals per step
//! and the same edges in the same storage order.

use libergm::{
    Attributes, Coefs, DiscordTnt, DrawCache, Dyad, DynNet, Rng, StergmModel, TergmControl, TergmStop, emhiv,
};
use libergm_cref::{self as cref, CDynNet, CModel};

#[test]
fn rng_streams_match() {
    let _c_rng = cref::lock();
    for seed in [0, 1, 42, u64::MAX] {
        cref::rng::seed(seed);
        let mut rng = Rng::seed_from(seed);
        for _ in 0..1_000 {
            assert_eq!(rng.next_u64(), cref::rng::next_u64());
        }
        for n in [1, 2, 3, 7, 1_000, u32::MAX] {
            for _ in 0..100 {
                assert_eq!(rng.below(n), cref::rng::below(n));
            }
        }
        for _ in 0..1_000 {
            assert_eq!(rng.unif().to_bits(), cref::rng::unif().to_bits());
        }
    }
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
/// additions, and drawn with its own generator (not the C engine's).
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

    fn codes(&self, name: &str) -> &[u32] {
        &self.codes[LEVELS.iter().position(|&(n, _)| n == name).unwrap()]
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
}

/// A network's model in both engines.
struct Spec {
    c_form: &'static str,
    c_form_attrs: &'static [&'static str],
    model: fn(&Attributes) -> Result<StergmModel, libergm::Error>,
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
            c_form: "emhiv_main",
            c_form_attrs: &["age.grp", "race", "deg.casl", "role.class"],
            model: emhiv::main,
            form: ongoing_coefs(24, 4, &mut rng),
            pers: Some(pers.clone()),
            discordance_fraction: 0.5,
        },
        Spec {
            c_form: "emhiv_casl",
            c_form_attrs: &["age.grp", "race", "deg.main", "role.class"],
            model: emhiv::casual,
            form: ongoing_coefs(23, 3, &mut rng),
            pers: Some(pers),
            discordance_fraction: 0.5,
        },
        Spec {
            c_form: "emhiv_ooff",
            c_form_attrs: &["age.grp", "race", "risk.grp", "deg.tot", "role.class"],
            model: emhiv::one_off,
            form: one_off,
            pers: None,
            discordance_fraction: 0.0,
        },
    ]
}

fn rust_edges(dn: &DynNet) -> Vec<(u32, u32)> {
    dn.network().edges().iter().map(|d| d.nodes()).collect()
}

/// `n_steps` time steps of each network in both engines from the same seed,
/// with the edges coefficient moving between steps (like EpiModel's edges
/// correction) and nodes deleted and added every 4 steps.
#[test]
fn steps_match_draw_for_draw() {
    let _c_rng = cref::lock();
    let control = TergmControl { min_steps: 1_000, max_steps: 30_000, pval: 0.2, add: 1.0 };
    for (k, spec) in specs().into_iter().enumerate() {
        let mut pop = Population::new(2_000, 100 + k as u64);
        let mut c_dn = CDynNet::new(pop.n(), &[]);
        let mut dn = DynNet::new(pop.n(), []);
        let seed = 1_000 + k as u64;
        cref::rng::seed(seed);
        let mut rng = Rng::seed_from(seed);
        let proposal = DiscordTnt::new(spec.discordance_fraction).unwrap();
        let mut stop = TergmStop::new(control).unwrap();
        let mut form = spec.form.clone();
        for t in 0..24 {
            if t > 0 && t % 4 == 0 {
                let ids = pop.churn(5, 7);
                c_dn.delete_nodes(&ids);
                c_dn.add_nodes(7);
                dn.delete_nodes(&ids).unwrap();
                dn.add_nodes(7);
            }
            form[0] += 0.01 * (f64::from(t % 5) - 2.0);

            let attrs = pop.attributes();
            let model = (spec.model)(&attrs).unwrap();
            let coefs = model.coefs(&form, spec.pers.as_deref()).unwrap();
            let n_rust = dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng);

            let c_attrs: Vec<&[u32]> = spec.c_form_attrs.iter().map(|&a| pop.codes(a)).collect();
            let c_form = CModel { name: spec.c_form, coefs: &form, attrs: &c_attrs };
            let age = [pop.codes("age.grp")];
            let c_pers = spec.pers.as_deref().map(|coefs| CModel { name: "diss_agemix", coefs, attrs: &age });
            let control = [1_000.0, 30_000.0, 0.2, 1.0, spec.discordance_fraction];
            let n_c = c_dn.step(&c_form, c_pers.as_ref(), control);

            assert_eq!(n_rust, n_c, "{}: MH proposals at step {t}", spec.c_form);
            assert_eq!(rust_edges(&dn), c_dn.edges(), "{}: edges at step {t}", spec.c_form);
        }
        assert!(!c_dn.edges().is_empty(), "{}: no edges formed", spec.c_form);
    }
}

#[test]
fn exact_draws_match() {
    let _c_rng = cref::lock();
    let pop = Population::new(3_000, 5);
    let attrs = pop.attributes();
    let model = emhiv::one_off_formation(&attrs).unwrap();
    let mut values = vec![0.0; model.len()];
    values[0] = -6.0;
    values[3] = 0.8; // nodematch("race")
    values[20] = f64::NEG_INFINITY;
    let coefs = Coefs::new(&model, &values).unwrap();
    let names = ["age.grp", "race", "risk.grp", "deg.tot", "role.class"];
    let c_attrs: Vec<&[u32]> = names.iter().map(|&a| pop.codes(a)).collect();
    let c_model = CModel { name: "emhiv_ooff", coefs: &values, attrs: &c_attrs };

    let mut c_dn = CDynNet::new(pop.n(), &[(0, 1)]);
    let mut dn = DynNet::new(pop.n(), [Dyad::new(0, 1)]);
    for seed in 0..5 {
        cref::rng::seed(seed);
        let mut rng = Rng::seed_from(seed);
        let c_types = c_dn.draw_dyadindep(&c_model);
        let types = dn.draw_dyadindep(&model, &coefs, &attrs, &mut rng).unwrap();
        assert_eq!(types, c_types);
        assert_eq!(rust_edges(&dn), c_dn.edges(), "seed {seed}");
        assert!(dn.network().n_edges() > 100);
    }
}

/// Cached exact draws (`DynNet::draw_dyadindep` against C's
/// `dn_draw_dyadindep()`), through every path of the cache: the edges
/// coefficient moving (shift), another coefficient changing (reset), the
/// attributes changing (deg.tot redrawn) and nodes deleted and added.
#[test]
fn cached_exact_draws_match() {
    let _c_rng = cref::lock();
    let mut pop = Population::new(3_000, 9);
    let mut values = vec![0.0; 23];
    values[0] = -6.0;
    values[3] = 0.8;
    values[20] = f64::NEG_INFINITY;
    let names = ["age.grp", "race", "risk.grp", "deg.tot", "role.class"];
    let mut c_dn = CDynNet::new(pop.n(), &[]);
    let mut dn = DynNet::new(pop.n(), []);
    cref::rng::seed(3);
    let mut rng = Rng::seed_from(3);
    let mut redraw = Rng::seed_from(4);
    for t in 0..12 {
        match t % 4 {
            1 => values[0] += 0.05,
            2 => values[5] += 0.1,
            3 => {
                let deg_tot = LEVELS.iter().position(|&(n, _)| n == "deg.tot").unwrap();
                for code in &mut pop.codes[deg_tot] {
                    *code = redraw.below(4);
                }
            }
            _ if t > 0 => {
                let ids = pop.churn(4, 6);
                c_dn.delete_nodes(&ids);
                c_dn.add_nodes(6);
                dn.delete_nodes(&ids).unwrap();
                dn.add_nodes(6);
            }
            _ => {}
        }
        let attrs = pop.attributes();
        let model = emhiv::one_off_formation(&attrs).unwrap();
        let coefs = Coefs::new(&model, &values).unwrap();
        let c_attrs: Vec<&[u32]> = names.iter().map(|&a| pop.codes(a)).collect();
        let c_model = CModel { name: "emhiv_ooff", coefs: &values, attrs: &c_attrs };
        let c_types = c_dn.draw_dyadindep_cached(&c_model);
        let types = dn.draw_dyadindep(&model, &coefs, &attrs, &mut rng).unwrap();
        assert_eq!(types, c_types, "draw {t}");
        assert_eq!(rust_edges(&dn), c_dn.edges(), "draw {t}");
    }
}

/// A cache kept by the caller across networks rebuilt at every draw (the
/// EpiModel module): the same draws as C's network kept with its own cache,
/// while coefficients, attributes and the population change.
#[test]
fn kept_cache_draws_match() {
    let _c_rng = cref::lock();
    let mut pop = Population::new(3_000, 9);
    let mut values = vec![0.0; 23];
    values[0] = -6.0;
    values[3] = 0.8;
    values[20] = f64::NEG_INFINITY;
    let names = ["age.grp", "race", "risk.grp", "deg.tot", "role.class"];
    let mut c_dn = CDynNet::new(pop.n(), &[]);
    let mut cache = DrawCache::default();
    cref::rng::seed(5);
    let mut rng = Rng::seed_from(5);
    let mut redraw = Rng::seed_from(6);
    for t in 0..12 {
        match t % 3 {
            1 => values[0] += 0.05,
            2 => {
                let deg_tot = LEVELS.iter().position(|&(n, _)| n == "deg.tot").unwrap();
                for code in &mut pop.codes[deg_tot] {
                    *code = redraw.below(4);
                }
            }
            _ if t > 0 => {
                let ids = pop.churn(4, 6);
                c_dn.delete_nodes(&ids);
                c_dn.add_nodes(6);
            }
            _ => {}
        }
        let attrs = pop.attributes();
        let model = emhiv::one_off_formation(&attrs).unwrap();
        let coefs = Coefs::new(&model, &values).unwrap();
        let c_attrs: Vec<&[u32]> = names.iter().map(|&a| pop.codes(a)).collect();
        let c_model = CModel { name: "emhiv_ooff", coefs: &values, attrs: &c_attrs };
        let c_types = c_dn.draw_dyadindep_cached(&c_model);
        let mut dn = DynNet::new(pop.n(), []);
        let types = dn.draw_dyadindep_with(&model, &coefs, &attrs, &mut rng, &mut cache).unwrap();
        assert_eq!(types, c_types, "draw {t}");
        assert_eq!(rust_edges(&dn), c_dn.edges(), "draw {t}");
    }
}

/// A network kept between steps, as EpiModel's modules change it: nodes
/// deleted and added, the edges of some nodes removed (sexual cessation),
/// then `sync_edges` to the edited edgelist, then a step. Both engines keep
/// the same edges in the same order throughout.
#[test]
fn kept_networks_match() {
    let _c_rng = cref::lock();
    let control = TergmControl { min_steps: 1_000, max_steps: 30_000, pval: 0.2, add: 1.0 };
    let spec = specs().swap_remove(0); // main
    let mut pop = Population::new(2_000, 21);
    let mut c_dn = CDynNet::new(pop.n(), &[]);
    let mut dn = DynNet::new(pop.n(), []);
    cref::rng::seed(5);
    let mut rng = Rng::seed_from(5);
    let mut edit = Rng::seed_from(6);
    let proposal = DiscordTnt::new(spec.discordance_fraction).unwrap();
    let mut stop = TergmStop::new(control).unwrap();
    for t in 0..16 {
        if t > 0 {
            let ids = pop.churn(3, 4);
            c_dn.delete_nodes(&ids);
            c_dn.add_nodes(4);
            dn.delete_nodes(&ids).unwrap();
            dn.add_nodes(4);
            // another module's edits: the edges of 20 nodes go, and the
            // edgelist comes back sorted
            let gone: Vec<u32> = (0..20).map(|_| edit.below(pop.n())).collect();
            let mut el: Vec<(u32, u32)> =
                rust_edges(&dn).into_iter().filter(|(i, j)| !gone.contains(i) && !gone.contains(j)).collect();
            el.sort_unstable();
            let target: Vec<Dyad> = el.iter().map(|&e| Dyad::from(e)).collect();
            let (removed, added) = dn.sync_edges(&target);
            let (c_removed, c_added) = c_dn.sync_edges(&el);
            assert_eq!((removed as u32, added as u32), (c_removed, c_added), "sync at step {t}");
            assert_eq!(added, 0);
            assert_eq!(rust_edges(&dn), c_dn.edges(), "edges after the sync at step {t}");
        }
        let attrs = pop.attributes();
        let model = (spec.model)(&attrs).unwrap();
        let coefs = model.coefs(&spec.form, spec.pers.as_deref()).unwrap();
        let n_rust = dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng);
        let c_attrs: Vec<&[u32]> = spec.c_form_attrs.iter().map(|&a| pop.codes(a)).collect();
        let c_form = CModel { name: spec.c_form, coefs: &spec.form, attrs: &c_attrs };
        let age = [pop.codes("age.grp")];
        let pers = spec.pers.as_deref().unwrap();
        let c_pers = CModel { name: "diss_agemix", coefs: pers, attrs: &age };
        let n_c = c_dn.step(&c_form, Some(&c_pers), [1_000.0, 30_000.0, 0.2, 1.0, 0.5]);
        assert_eq!(n_rust, n_c, "MH proposals at step {t}");
        assert_eq!(rust_edges(&dn), c_dn.edges(), "edges after step {t}");
    }
}

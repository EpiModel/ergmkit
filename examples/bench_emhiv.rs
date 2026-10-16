//! Time per step of the EpiModelHIV-p networks, Rust against the C engine,
//! from the same seed and starting network (so the steps are the same, draw
//! for draw: checked here too).
//!
//! `cargo run --release --example bench_emhiv [n_nodes] [n_steps]`

use libergm::{Attributes, DiscordTnt, Dyad, DynNet, Rng, StergmModel, TergmControl, TergmStop, emhiv};
use libergm_cref::{self as cref, CDynNet, CModel};
use std::time::Instant;

const LEVELS: [(&str, u32); 7] = [
    ("age.grp", 5),
    ("race", 3),
    ("deg.casl", 4),
    ("deg.main", 3),
    ("role.class", 3),
    ("risk.grp", 5),
    ("deg.tot", 4),
];

struct Network {
    name: &'static str,
    c_form: &'static str,
    c_attrs: &'static [&'static str],
    model: fn(&Attributes) -> Result<StergmModel, libergm::Error>,
    mean_degree: f64,
    duration: bool,
}

fn coefs_formation(model: &StergmModel, form: &[f64]) -> libergm::Coefs {
    libergm::Coefs::new(&model.formation, form).unwrap()
}

#[allow(clippy::too_many_lines)] // a script
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: u32 = args.get(1).map_or(10_000, |a| a.parse().expect("n_nodes"));
    let n_steps: u32 = args.get(2).map_or(20, |a| a.parse().expect("n_steps"));

    let mut rng = Rng::seed_from(1);
    let codes: Vec<Vec<u32>> = LEVELS.iter().map(|&(_, l)| (0..n).map(|_| rng.below(l)).collect()).collect();
    let code = |name: &str| codes[LEVELS.iter().position(|&(m, _)| m == name).unwrap()].as_slice();
    let mut attrs = Attributes::new(n as usize);
    for (&(name, levels), c) in LEVELS.iter().zip(&codes) {
        attrs.insert(name, levels, c.clone()).unwrap();
    }

    let networks = [
        Network {
            name: "main",
            c_form: "emhiv_main",
            c_attrs: &["age.grp", "race", "deg.casl", "role.class"],
            model: emhiv::main,
            mean_degree: 0.4,
            duration: true,
        },
        Network {
            name: "casual",
            c_form: "emhiv_casl",
            c_attrs: &["age.grp", "race", "deg.main", "role.class"],
            model: emhiv::casual,
            mean_degree: 0.5,
            duration: true,
        },
        Network {
            name: "one-off",
            c_form: "emhiv_ooff",
            c_attrs: &["age.grp", "race", "risk.grp", "deg.tot", "role.class"],
            model: emhiv::one_off,
            mean_degree: 0.08,
            duration: false,
        },
    ];

    let _c_rng = cref::lock();
    println!("{n} nodes, {n_steps} steps per network (after 5 warm-up steps)");
    for net in &networks {
        let model = (net.model)(&attrs).unwrap();
        // edges for the target mean degree; role classes 0-0 and 1-1 never
        // pair; at most 2 (main) or 3 (casual) partners
        let mut form = vec![0.0; model.formation.len()];
        form[0] = (net.mean_degree / f64::from(n)).ln();
        let roles = form.len() - 3;
        form[roles] = f64::NEG_INFINITY;
        form[roles + 1] = f64::NEG_INFINITY;
        if net.duration {
            form[roles - 1] = f64::NEG_INFINITY; // degrange(from)
        }
        let pers = net.duration.then(|| vec![3.5, 0.3, 0.3, 0.3, 0.3, 0.3]);
        let coefs = model.coefs(&form, pers.as_deref()).unwrap();

        // a starting network near the target edge count
        let mut start = Vec::new();
        let mut degree = vec![0u32; n as usize];
        let mut seen = std::collections::HashSet::new();
        let role = code("role.class");
        while start.len() < (f64::from(n) * net.mean_degree / 2.0) as usize {
            let (i, j) = (rng.below(n), rng.below(n));
            let ok = i != j
                && !(role[i as usize] == role[j as usize] && role[i as usize] < 2)
                && degree[i as usize] < 2
                && degree[j as usize] < 2
                && seen.insert(Dyad::new(i, j));
            if ok {
                degree[i as usize] += 1;
                degree[j as usize] += 1;
                start.push((i, j));
            }
        }

        let df = if net.duration { 0.5 } else { 0.0 };
        let proposal = DiscordTnt::new(df).unwrap();
        let mut stop = TergmStop::new(TergmControl::default()).unwrap();
        let mut dn = DynNet::new(n, start.iter().map(|&e| Dyad::from(e)));
        let mut c_dn = CDynNet::new(n, &start);
        let c_attrs: Vec<&[u32]> = net.c_attrs.iter().map(|&a| code(a)).collect();
        let age = [code("age.grp")];
        let c_form = CModel { name: net.c_form, coefs: &form, attrs: &c_attrs };
        let c_pers = pers.as_deref().map(|coefs| CModel { name: "diss_agemix", coefs, attrs: &age });
        let control = [5_000.0, 100_000.0, 0.2, 1.0, df];

        let mut step_rng = Rng::seed_from(99);
        cref::rng::seed(99);
        let (mut t_rust, mut t_c, mut n_mh) = (0.0, 0.0, 0u64);
        for t in 0..n_steps + 5 {
            let t0 = Instant::now();
            let a = dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut step_rng);
            let t1 = Instant::now();
            let b = c_dn.step(&c_form, c_pers.as_ref(), control);
            let t2 = Instant::now();
            assert_eq!(a, b, "{}: MH proposals differ at step {t}", net.name);
            if t >= 5 {
                t_rust += (t1 - t0).as_secs_f64();
                t_c += (t2 - t1).as_secs_f64();
                n_mh += u64::from(a);
            }
        }
        let same = dn.network().edges().iter().map(|d| d.nodes()).eq(c_dn.edges());
        assert!(same, "{}: edges differ", net.name);
        if !net.duration {
            // the exact draw of the same model (C's uncached draw)
            let (mut t_rust_x, mut t_c_x) = (0.0, 0.0);
            let mut draw_rng = Rng::seed_from(7);
            cref::rng::seed(7);
            for _ in 0..n_steps {
                let t0 = Instant::now();
                dn.draw_dyadindep(&model.formation, &coefs_formation(&model, &form), &attrs, &mut draw_rng)
                    .unwrap();
                let t1 = Instant::now();
                c_dn.draw_dyadindep(&c_form);
                t_rust_x += (t1 - t0).as_secs_f64();
                t_c_x += t1.elapsed().as_secs_f64();
            }
            let same = dn.network().edges().iter().map(|d| d.nodes()).eq(c_dn.edges());
            println!(
                "{:8} exact draw, {:6} edges: Rust {:6.2} ms/draw, C {:6.2} ms/draw (Rust/C {:.2}); same draws: {same}",
                net.name,
                dn.network().n_edges(),
                1e3 * t_rust_x / f64::from(n_steps),
                1e3 * t_c_x / f64::from(n_steps),
                t_rust_x / t_c_x,
            );
        }
        println!(
            "{:8} {:6} edges, {:7.0} proposals/step: Rust {:6.2} ms/step, C {:6.2} ms/step (Rust/C {:.2}); same chain: {same}",
            net.name,
            dn.network().n_edges(),
            n_mh as f64 / f64::from(n_steps),
            1e3 * t_rust / f64::from(n_steps),
            1e3 * t_c / f64::from(n_steps),
            t_rust / t_c,
        );
    }
}

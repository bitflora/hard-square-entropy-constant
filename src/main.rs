mod bound;
mod ctmrg;
mod ctmrg_rot;
mod float;
mod gpu;
mod linalg;
mod mpf;
mod vumps;

use ctmrg::{converge, State};
use float::Float;
use mpf::MpF;
use std::io::Write;
use std::time::Instant;

/// Baxter 1998 (43 decimals).
const BAXTER: &str = "1.5030480824753322643220663294755536893857810";
/// Chan & Rechnitzer 2014 (arXiv:1210.5189, Table I) estimate at n = 256: the lower
/// bound ...29947 with the last two digits replaced by (65).
const CHAN_EST: &str =
    "1.50304808247533226432206632947555368938578103861030506202810173593385039692344038046329965";
/// Chan & Rechnitzer rigorous lower bound (89 decimals).
const CHAN_LB: &str =
    "1.50304808247533226432206632947555368938578103861030506202810173593385039692344038046329947";

struct Args {
    limbs: usize,
    nmax: usize,
    nstart: usize,
    tol_exp: f64,
    max_iter: usize,
    grow: f64,
    z: f64,
    digits: usize,
    out: Option<String>,
    sizes: Option<Vec<usize>>,
    margin: f64,
    bound: bool,
    bound_min: usize,
    checkpoint: Option<String>,
    resume: Option<String>,
    vumps: bool,
    kdim: usize,
    rot: bool,
}

fn parse_args() -> Args {
    let mut a = Args {
        limbs: 4,
        nmax: 20,
        nstart: 2,
        tol_exp: -1.0,
        max_iter: 400,
        grow: 1.0,
        z: 1.0,
        digits: 0,
        out: None,
        sizes: None,
        margin: -3.0,
        bound: false,
        bound_min: 0,
        checkpoint: None,
        resume: None,
        vumps: false,
        kdim: 6,
        rot: false,
    };
    let v: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < v.len() {
        let k = v[i].as_str();
        let val = v.get(i + 1).cloned().unwrap_or_default();
        match k {
            "--limbs" => a.limbs = val.parse().unwrap(),
            "--nmax" => a.nmax = val.parse().unwrap(),
            "--nstart" => a.nstart = val.parse().unwrap(),
            "--tol" => a.tol_exp = val.parse().unwrap(),
            "--max-iter" => a.max_iter = val.parse().unwrap(),
            "--grow" => a.grow = val.parse().unwrap(),
            "--z" => a.z = val.parse().unwrap(),
            "--digits" => a.digits = val.parse().unwrap(),
            "--bound" => {
                a.bound = val == "1";
            }
            "--bound-min" => a.bound_min = val.parse().unwrap(),
            "--checkpoint" => a.checkpoint = Some(val),
            "--resume" => a.resume = Some(val),
            "--vumps" => a.vumps = val == "1",
            "--kdim" => a.kdim = val.parse().unwrap(),
            "--gpu" => gpu::enable(val == "1"),
            "--margin" => a.margin = val.parse().unwrap(),
            "--out" => a.out = Some(val),
            "--rot" => a.rot = val == "1",
            "--sizes" => a.sizes = Some(val.split(',').map(|s| s.parse().unwrap()).collect()),
            _ => panic!("unknown arg {k}"),
        }
        i += 2;
    }
    a
}

fn agree(a: &str, b: &str) -> usize {
    // number of matching decimal places
    let pa = a.find('.').unwrap();
    let pb = b.find('.').unwrap();
    if a[..pa] != b[..pb] {
        return 0;
    }
    a[pa + 1..].chars().zip(b[pb + 1..].chars()).take_while(|(x, y)| x == y).count()
}

fn schedule(args: &Args) -> Vec<usize> {
    if let Some(s) = &args.sizes {
        return s.clone();
    }
    let mut v = vec![];
    let mut n = args.nstart;
    while n <= args.nmax {
        v.push(n);
        let nn = ((n as f64) * args.grow).round() as usize;
        n = if nn > n { nn } else { n + 1 };
    }
    v
}

/// VUMPS on the row transfer matrix (independent of the CTMRG code path).
fn run_vumps<T: Float>(args: &Args) {
    let bits_digits = if args.limbs == 0 { 15 } else { (64.0 * args.limbs as f64 * 0.30103) as usize };
    let digits = if args.digits > 0 { args.digits } else { bits_digits.saturating_sub(8) };
    let log10_tol = if args.tol_exp < 0.0 { args.tol_exp } else { -(digits as f64) - 3.0 };
    eprintln!("# VUMPS ; arithmetic {} ; print {digits} digits ; log10 tol {log10_tol} ; margin {} ; kdim {}", T::name(), args.margin, args.kdim);
    if let Some(g) = gpu::get() {
        eprintln!("# GPU: {}", g.info);
    }
    let mut out: Option<std::fs::File> = args.out.as_ref().map(|p| std::fs::File::create(p).unwrap());
    let header = "chi,c0,c1,iters,secs,log10_dk,log10_cmin,log10_eps,mv_t,mv_ac,mv_c,agree_baxter,agree_chan,kappa";
    println!("{header}");
    if let Some(f) = out.as_mut() {
        writeln!(f, "{header}").unwrap();
    }
    let mut v = match &args.resume {
        Some(p) => {
            let v = vumps::Vumps::<T>::load(p).expect("cannot read VUMPS checkpoint");
            eprintln!("# resumed from {p}: chi={} ({},{})", v.chi(), v.c0, v.c1);
            v
        }
        None => vumps::Vumps::<T>::initial(),
    };
    let t_all = Instant::now();
    for chi in schedule(args) {
        if chi < v.chi() {
            continue;
        }
        let t0 = Instant::now();
        if chi > v.chi() {
            v.expand(chi - v.chi());
        }
        v.mv = [0; 3];
        let (k, it, dk, eps) = vumps::converge(&mut v, log10_tol, args.margin, args.max_iter, args.kdim, std::env::var_os("HSQ_VERBOSE").is_some());
        let ks = k.to_dec(digits);
        let line = format!(
            "{},{},{},{},{:.2},{:.2},{:.2},{:.2},{},{},{},{},{},{}",
            v.chi(),
            v.c0,
            v.c1,
            it,
            t0.elapsed().as_secs_f64(),
            dk,
            v.log10_cmin(),
            eps.log10_abs(),
            v.mv[0],
            v.mv[1],
            v.mv[2],
            agree(&ks, BAXTER),
            agree(&ks, CHAN_EST),
            ks
        );
        println!("{line}");
        if let Some(f) = out.as_mut() {
            writeln!(f, "{line}").unwrap();
            f.flush().unwrap();
        }
        if let Some(p) = &args.checkpoint {
            let bytes = v.save(p).expect("checkpoint write failed");
            eprintln!("# checkpoint chi={} -> {p} ({:.1} MB)", v.chi(), bytes as f64 / 1e6);
        }
    }
    eprintln!("# total {:.1}s", t_all.elapsed().as_secs_f64());
}

/// CTMRG on the 45-degree rotated lattice (diagonal corners; `ctmrg_rot.rs`).
fn run_rot<T: Float>(args: &Args) {
    assert!(args.z == 1.0, "--rot 1 supports z = 1 only");
    let bits_digits = if args.limbs == 0 { 15 } else { (64.0 * args.limbs as f64 * 0.30103) as usize };
    let digits = if args.digits > 0 { args.digits } else { bits_digits.saturating_sub(8) };
    let log10_tol = if args.tol_exp < 0.0 { args.tol_exp } else { -(digits as f64) - 3.0 };
    eprintln!("# rotated CTMRG ; arithmetic {} ; print {digits} digits ; log10 tol {log10_tol} ; margin {}", T::name(), args.margin);
    if let Some(g) = gpu::get() {
        eprintln!("# GPU: {}", g.info);
    }
    let mut out: Option<std::fs::File> = args.out.as_ref().map(|p| std::fs::File::create(p).unwrap());
    let header = "n,n0,n1,iters,secs,log10_dk,log10_last_kept,log10_first_dropped,agree_baxter,agree_chan,kappa";
    println!("{header}");
    if let Some(f) = out.as_mut() {
        writeln!(f, "{header}").unwrap();
    }
    let mut st = match &args.resume {
        Some(p) => {
            let s = ctmrg_rot::RotState::<T>::load(p).expect("cannot read checkpoint");
            eprintln!("# resumed from {p}: n0={} n1={}", s.n0(), s.n1());
            s
        }
        None => ctmrg_rot::RotState::<T>::initial(),
    };
    let t_all = Instant::now();
    for n in schedule(args) {
        if n < st.n() {
            continue;
        }
        let t0 = Instant::now();
        let (s2, k, it, info, dk) = ctmrg_rot::converge(st, n, log10_tol, args.margin, args.max_iter);
        st = s2;
        let ks = k.to_dec(digits);
        let last_kept = info.spectrum.get(n - 1).map(|x| x.0.log10_abs()).unwrap_or(f64::NAN);
        let first_drop = info.spectrum.get(n).map(|x| x.0.log10_abs()).unwrap_or(f64::NAN);
        let line = format!(
            "{},{},{},{},{:.2},{:.2},{:.2},{:.2},{},{},{}",
            n,
            st.n0(),
            st.n1(),
            it,
            t0.elapsed().as_secs_f64(),
            dk,
            last_kept,
            first_drop,
            agree(&ks, BAXTER),
            agree(&ks, CHAN_EST),
            ks
        );
        println!("{line}");
        if let Some(f) = out.as_mut() {
            writeln!(f, "{line}").unwrap();
            f.flush().unwrap();
        }
        if let Some(p) = &args.checkpoint {
            let bytes = st.save(p).expect("checkpoint write failed");
            eprintln!("# checkpoint n={n} -> {p} ({:.1} MB)", bytes as f64 / 1e6);
        }
    }
    eprintln!("# total {:.1}s", t_all.elapsed().as_secs_f64());
}

fn run<T: Float>(args: &Args) {
    if args.rot {
        return run_rot::<T>(args);
    }
    if args.vumps {
        return run_vumps::<T>(args);
    }
    let bits_digits = if args.limbs == 0 { 15 } else { (64.0 * args.limbs as f64 * 0.30103) as usize };
    let digits = if args.digits > 0 { args.digits } else { bits_digits.saturating_sub(8) };
    let log10_tol = if args.tol_exp < 0.0 { args.tol_exp } else { -(digits as f64) - 3.0 };
    eprintln!(
        "# arithmetic {} ; z = {} ; print {} digits ; log10 tol {} ; margin {}",
        T::name(),
        args.z,
        digits,
        log10_tol,
        args.margin
    );
    if let Some(g) = gpu::get() {
        eprintln!("# GPU: {}", g.info);
    }
    let mut out: Option<std::fs::File> = args.out.as_ref().map(|p| std::fs::File::create(p).unwrap());
    let header = "n,n0,n1,iters,secs,log10_dk,log10_last_kept,log10_first_dropped,agree_baxter,agree_chan,kappa,lb_iters,log10_kappa_minus_lb,lb,rho";
    println!("{header}");
    if let Some(f) = out.as_mut() {
        writeln!(f, "{header}").unwrap();
    }
    let mut st = match &args.resume {
        Some(p) => {
            let s = State::<T>::load(p).expect("cannot read checkpoint");
            eprintln!("# resumed from {p}: n0={} n1={}", s.n0(), s.n1());
            s
        }
        None => State::<T>::initial(args.z),
    };
    let sizes: Vec<usize> = if let Some(s) = &args.sizes {
        s.clone()
    } else {
        let mut v = vec![];
        let mut n = args.nstart;
        while n <= args.nmax {
            v.push(n);
            let nn = ((n as f64) * args.grow).round() as usize;
            n = if nn > n { nn } else { n + 1 };
        }
        v
    };
    let t_all = Instant::now();
    for &n in &sizes {
        let t0 = Instant::now();
        let (s2, k, it, info, dk) = converge(st, n, log10_tol, args.margin, args.max_iter);
        st = s2;
        let secs = t0.elapsed().as_secs_f64();
        let pr = ctmrg::prof_report();
        eprintln!(
            "# n={n} it={it} time split: expand {:.2}s eigen {:.2}s project {:.2}s kappa {:.2}s",
            pr[0], pr[1], pr[2], pr[3]
        );
        let ks = k.to_dec(digits);
        let last_kept = info.spectrum.get(n - 1).map(|x| x.0.log10_abs()).unwrap_or(f64::NAN);
        let first_drop = info.spectrum.get(n).map(|x| x.0.log10_abs()).unwrap_or(f64::NAN);
        let line = format!(
            "{},{},{},{},{:.2},{:.2},{:.2},{:.2},{},{},{}",
            n,
            st.n0(),
            st.n1(),
            it,
            secs,
            dk,
            last_kept,
            first_drop,
            agree(&ks, BAXTER),
            agree(&ks, CHAN_EST),
            ks
        );
        let line = if args.bound && n >= args.bound_min {
            let b = bound::lower_bound(&st, -(digits as f64) - 2.0, 2000);
            format!(
                "{},{},{:.2},{}",
                line,
                b.iters,
                if k > b.bound { (k - b.bound).log10_abs() } else { -(b.bound - k).log10_abs() },
                b.bound.to_dec(digits)
            )
        } else {
            format!("{line},,,")
        };
        let line = format!("{},{}", line, st.density().to_dec(digits));
        println!("{line}");
        if let Some(f) = out.as_mut() {
            writeln!(f, "{line}").unwrap();
            f.flush().unwrap();
        }
        if let Some(p) = &args.checkpoint {
            let bytes = st.save(p).expect("checkpoint write failed");
            eprintln!("# checkpoint n={n} -> {p} ({:.1} MB)", bytes as f64 / 1e6);
        }
    }
    eprintln!("# total {:.1}s", t_all.elapsed().as_secs_f64());
    let _ = CHAN_LB;
}

fn main() {
    let args = parse_args();
    match args.limbs {
        0 => run::<f64>(&args),
        2 => run::<MpF<2>>(&args),
        3 => run::<MpF<3>>(&args),
        4 => run::<MpF<4>>(&args),
        5 => run::<MpF<5>>(&args),
        6 => run::<MpF<6>>(&args),
        7 => run::<MpF<7>>(&args),
        8 => run::<MpF<8>>(&args),
        9 => run::<MpF<9>>(&args),
        10 => run::<MpF<10>>(&args),
        11 => run::<MpF<11>>(&args),
        12 => run::<MpF<12>>(&args),
        14 => run::<MpF<14>>(&args),
        16 => run::<MpF<16>>(&args),
        l => panic!("unsupported limb count {l}"),
    }
}

//! Native implementation of the SPoRC 1.1.1 spatial sablefish vignette.
//! R array offsets are column-major, with zero-based indices inside Rust.
//! See README.md for source, limitations and verification. GPL-3.0-only.
mod ad;
mod comps;
mod tags;
use ad::{c, V, ZERO};
use std::{
    collections::HashMap,
    ffi::{c_char, CStr},
    io::{Cursor, Read},
    sync::OnceLock,
};

pub struct Inputs(HashMap<String, Vec<f64>>);
impl Inputs {
    pub fn get(&self, k: &str) -> &[f64] {
        &self.0[k]
    }
    fn read(path: &str) -> Self {
        let buf = std::fs::read(path).unwrap();
        let mut r = Cursor::new(&buf);
        let number = |r: &mut Cursor<&Vec<u8>>| {
            let mut n = [0; 4];
            r.read_exact(&mut n).unwrap();
            u32::from_ne_bytes(n) as usize
        };
        let mut map = HashMap::new();
        while (r.position() as usize) < buf.len() {
            let n = number(&mut r);
            assert!(n < 256);
            let mut key = vec![0; n];
            r.read_exact(&mut key).unwrap();
            let n = number(&mut r);
            assert!(n <= buf.len() / 8);
            let a = (0..n)
                .map(|_| {
                    let mut a = [0; 8];
                    r.read_exact(&mut a).unwrap();
                    f64::from_ne_bytes(a)
                })
                .collect();
            map.insert(String::from_utf8(key).unwrap(), a);
        }
        Self(map)
    }
    fn param<'a>(&'a self, k: &str, x: &'a [V]) -> impl Fn(usize) -> V + 'a {
        let p = self.get(&format!("p.{k}"));
        let m = self.get(&format!("m.{k}"));
        move |i| {
            if m[i] == 0. {
                c(p[i])
            } else {
                x[m[i] as usize - 1]
            }
        }
    }
}
const R: usize = 5;
const Y: usize = 62;
const A: usize = 30;
const RY: usize = R * Y;
const STOCK: usize = RY * A * 2;
const N: usize = 1032;
type Row = [V; R];
const EMPTY: Row = [ZERO; R];

fn normal(x: V, sd: f64) -> V {
    let d = x.v / (sd * sd);
    x.unary(0.9189385332046727 + sd.ln() + 0.5 * x.v * d, d)
}
fn softmax(f: impl Fn(usize) -> V) -> Row {
    let mut a = std::array::from_fn(|i| if i == 0 { ZERO } else { f(i - 1) });
    let peak = a.iter().fold(0f64, |v, x| v.max(x.v));
    let mut t = ZERO;
    for p in &mut a {
        *p = (*p - peak).exp();
        t = t + *p;
    }
    a.map(|p| p / t)
}
fn block(a: usize) -> usize {
    if a < 6 {
        0
    } else if a < 15 {
        1
    } else {
        2
    }
}
fn redistribute(n: &Row, m: &[V], a: usize) -> Row {
    if a == 0 {
        return *n;
    }
    let k = 25 * block(a);
    std::array::from_fn(|j| (0..R).fold(ZERO, |s, i| s + n[i] * m[k + i + R * j]))
}
// Solve (I - survival * P')n = source. The matrix is strictly column
// diagonally dominant since each row of P sums to one and M is positive.
fn plus_group(mut b: Row, m: &[V], survival: f64) -> Row {
    let mut mat = [EMPTY; R];
    for i in 0..R {
        for j in 0..R {
            mat[i][j] = c(if i == j { 1. } else { 0. }) - m[50 + j + R * i] * survival;
        }
    }
    for i in 0..R {
        for j in i + 1..R {
            let q = mat[j][i] / mat[i][i];
            b[j] = b[j] - q * b[i];
            for k in i + 1..R {
                mat[j][k] = mat[j][k] - q * mat[i][k];
            }
        }
    }
    for i in (0..R).rev() {
        for j in i + 1..R {
            b[i] = b[i] - mat[i][j] * b[j];
        }
        b[i] = b[i] / mat[i][i];
    }
    b
}
fn selectivity(x: V, k: V, dome: bool) -> [V; A] {
    let peak = x.exp();
    let slope = k.exp();
    let width = if dome {
        ((peak * peak + slope * slope * 4.).sqrt() - peak) * 0.5
    } else {
        ZERO
    };
    std::array::from_fn(|a| {
        let bin = c((a + 1) as f64);
        if dome {
            ((peak * (bin / peak).ln() + peak - bin) / width).exp()
        } else {
            ((bin - peak) * slope).logistic()
        }
    })
}
fn values(xs: &[V]) -> Vec<f64> {
    xs.iter().map(|x| x.v).collect()
}
const COMPONENTS: usize = 11;
const REPORT: usize = 2 * RY + 75 + 3;
const OUT: usize = 1 + N + COMPONENTS + REPORT;

fn evaluate(d: &Inputs, par: &[f64]) -> Vec<f64> {
    assert_eq!(par.len(), N);
    let x = &ad::begin(par);
    let mpar = d.param("move_pars", x);
    let mut mov = [ZERO; 75];
    for (b, a) in [0, 6, 15].into_iter().enumerate() {
        for i in 0..R {
            let row = softmax(|j| mpar(i + R * (j + 4 * Y * a)));
            for j in 0..R {
                mov[25 * b + i + 5 * j] = row[j];
            }
        }
    }
    let r0 = d.param("ln_global_R0", x)(0).exp();
    let means = softmax(d.param("Rec_prop", x)).map(|p| p * r0);
    let recdev = d.param("ln_RecDevs", x);
    let initdev = d.param("ln_InitDevs", x);
    let sd = d.get("p.ln_sigmaR");
    let nat = d.get("Fixed_natmort")[0];
    let survival = (-nat).exp();
    let mut init_pen = ZERO;
    let mut n = [[EMPTY; A]; 2];
    let mut eq = means.map(|v| v * 0.5);
    for a in 1..A {
        eq = redistribute(&eq, &mov, a - 1).map(|v| v * survival);
        if a == A - 1 {
            eq = plus_group(eq, &mov, survival);
        }
        for r in 0..R {
            let dev = initdev(r + R * (a - 1));
            init_pen = init_pen + normal(dev, sd[0].exp());
            n[0][a][r] = eq[r] * dev.exp();
        }
    }
    n[1] = n[0];
    let fish = d.param("ln_fish_fixed_sel_pars", x);
    let srv = d.param("ln_srv_fixed_sel_pars", x);
    let fq = d.param("ln_srv_q", x);
    let q = [fq(0).exp(), fq(5).exp()];
    let mut fs = [[[[ZERO; A]; 2]; 2]; 2];
    let mut ss = [[[ZERO; A]; 2]; 2];
    for f in 0..2 {
        for s in 0..2 {
            for b in 0..(2 - f) {
                let i = 10 * (b + 2 * (s + 2 * f));
                fs[f][s][b] = selectivity(fish(i), fish(i + 5), f == 1);
            }
            let i = 10 * (s + 2 * f);
            ss[f][s] = selectivity(srv(i), srv(i + 5), false);
        }
    }
    let wt = d.get("WAA");
    let mat = d.get("MatAA");
    let wt_f = d.get("WAA_fish");
    let use_c = d.get("UseCatch");
    let use_i = d.get("UseSrvIdx");
    let obs_c = d.get("ObsCatch");
    let obs_i = d.get("ObsSrvIdx");
    let se_i = d.get("ObsSrvIdx_SE");
    let offset = d.get("addtosrvidx")[0];
    let fdev = d.param("ln_F_devs", x);
    let fm = d.param("ln_F_mean", x);
    let mut scalar = [ZERO; RY * 2];
    let mut f_pen = ZERO;
    for i in 0..RY * 2 {
        if use_c[i] > 0. {
            scalar[i] = (fm(i % R + R * (i / RY)) + fdev(i)).exp();
            f_pen = f_pen + normal(fdev(i), 1.);
        }
    }
    let mut rec_pen = ZERO;
    let mut ssb = [ZERO; RY];
    let mut rec = [ZERO; RY];
    let mut ft = vec![ZERO; STOCK];
    let mut caa = vec![ZERO; 2 * STOCK];
    let mut iaa = vec![ZERO; 2 * STOCK];
    let mut catches = [ZERO; 2 * RY];
    let mut index = [ZERO; 2 * RY];
    for y in 0..Y {
        for r in 0..R {
            let j = r + R * y;
            rec[j] = if y == Y - 1 {
                means[r]
            } else {
                let sig = sd[usize::from(y >= 15)].exp();
                rec_pen = rec_pen + normal(recdev(j), sig);
                means[r] * (recdev(j) - 0.5 * sig * sig).exp()
            };
            n[0][0][r] = rec[j] * 0.5;
            n[1][0][r] = n[0][0][r];
        }
        let mut next = [[EMPTY; A]; 2];
        for s in 0..2 {
            for a in 0..A {
                let abundance = redistribute(&n[s][a], &mov, a);
                for r in 0..R {
                    let j = r + R * y;
                    let i = j + RY * (a + A * s);
                    let num = abundance[r];
                    if s == 0 {
                        ssb[j] = ssb[j] + num * (wt[i] * mat[i]);
                    }
                    let fa = [
                        scalar[j] * fs[0][s][usize::from(y >= 56)][a],
                        scalar[j + RY] * fs[1][s][0][a],
                    ];
                    ft[i] = fa[0] + fa[1];
                    let z = ft[i] + nat;
                    let surv = (-z).exp();
                    let mid = num * (z * (-0.5)).exp();
                    let catch_factor = num * (c(1.) - surv) / z;
                    let age = (a + 1).min(A - 1);
                    next[s][age][r] = next[s][age][r] + num * surv;
                    for f in 0..2 {
                        let k = i + STOCK * f;
                        let t = j + RY * f;
                        caa[k] = fa[f] * catch_factor;
                        iaa[k] = mid * ss[f][s][a];
                        catches[t] = catches[t] + caa[k] * wt_f[k];
                        index[t] = index[t] + iaa[k];
                    }
                }
            }
        }
        n = next;
    }
    let mut c_loss = ZERO;
    let mut i_loss = ZERO;
    for j in 0..RY * 2 {
        if use_c[j] > 0. {
            c_loss = c_loss + normal(catches[j].ln() - obs_c[j].ln(), 0.05) + 1.;
        }
        if use_i[j] > 0. {
            i_loss = i_loss
                + normal(
                    (index[j] * q[j / RY] + offset).ln() - (obs_i[j] + offset).ln(),
                    se_i[j],
                );
        }
    }
    let tr = d.param("Tag_Reporting_Pars", x);
    let report = [tr(0).logistic(), tr(5).logistic()];
    let theta = d.param("ln_tag_theta", x)(0).exp();
    let mut reporting_pen = ZERO;
    for p in report {
        reporting_pen = reporting_pen - ((p + 0.0001).ln() + (c(1.0001) - p).ln()) * 5.;
    }
    // Missing year in the vignette makes the Dirichlet log-probability sum empty.
    // Retain 15 * (5 * lgamma(2.5) - lgamma(12.5)) as SPoRC does.
    let move_pen = -259.6639973935777;
    let comp = comps::compositions(d, &values(&caa), &values(&iaa));
    let tag = tags::tags(d, &values(&ft), &values(&mov), &values(&report), theta.v);
    let loss = c_loss + i_loss + f_pen + rec_pen + init_pen + reporting_pen;
    let g = ad::reverse(
        N,
        loss,
        &[
            (&caa, &comp.dc),
            (&iaa, &comp.ds),
            (&ft, &tag.df),
            (&mov, &tag.dm),
            (&report, &tag.dr),
            (&[theta], &[tag.dt]),
        ],
    );
    let pieces = [
        c_loss.v,
        i_loss.v,
        comp.fish_age,
        comp.fish_len,
        comp.survey_age,
        f_pen.v,
        rec_pen.v,
        init_pen.v,
        tag.nll,
        move_pen,
        reporting_pen.v,
    ];
    let mut out = Vec::with_capacity(OUT);
    out.push(pieces.iter().sum());
    out.extend(g);
    out.extend(pieces);
    out.extend(values(&ssb));
    out.extend(values(&rec));
    out.extend(values(&mov));
    out.extend([report[0].v, report[1].v, theta.v]);
    assert_eq!(out.len(), OUT);
    out
}

static INPUTS: OnceLock<Inputs> = OnceLock::new();
// All FFI calls return status 0 on success. Keep panics inside Rust.
#[no_mangle]
unsafe extern "C" fn sp_init(path: *const *const c_char, status: *mut i32) {
    *status = std::panic::catch_unwind(|| {
        let path = CStr::from_ptr(*path).to_str().unwrap();
        assert!(INPUTS.set(Inputs::read(path)).is_ok());
    })
    .is_err() as i32;
}
#[no_mangle]
unsafe extern "C" fn sp_eval(
    n: *const i32,
    x: *const f64,
    len: *const i32,
    out: *mut f64,
    status: *mut i32,
) {
    *status = std::panic::catch_unwind(|| {
        assert_eq!(*n, N as i32);
        assert_eq!(*len, OUT as i32);
        let a = evaluate(INPUTS.get().unwrap(), std::slice::from_raw_parts(x, N));
        std::slice::from_raw_parts_mut(out, OUT).copy_from_slice(&a);
    })
    .is_err() as i32;
}
// Central differences of exact gradients and reports, one column per parameter.
#[no_mangle]
unsafe extern "C" fn sp_hess(
    n: *const i32,
    x: *const f64,
    len: *const i32,
    out: *mut f64,
    h: *const f64,
    workers: *const i32,
    status: *mut i32,
) {
    *status = std::panic::catch_unwind(|| {
        const D: usize = N + REPORT;
        assert_eq!(*n, N as i32);
        assert_eq!(*len, (N * D) as i32);
        let step = *h;
        let x = std::slice::from_raw_parts(x, N);
        let o = std::slice::from_raw_parts_mut(out, D * N);
        let chunk = N.div_ceil((*workers).clamp(1, 16) as usize);
        std::thread::scope(|scope| {
            for (b, columns) in o.chunks_mut(chunk * D).enumerate() {
                scope.spawn(move || {
                    let d = INPUTS.get().unwrap();
                    let mut v = x.to_vec();
                    for (j, column) in columns.chunks_mut(D).enumerate() {
                        let k = b * chunk + j;
                        v[k] = x[k] + step;
                        let p = evaluate(d, &v);
                        v[k] = x[k] - step;
                        let m = evaluate(d, &v);
                        v[k] = x[k];
                        for (i, a) in column.iter_mut().enumerate() {
                            let t = i + 1 + if i < N { 0 } else { COMPONENTS };
                            *a = (p[t] - m[t]) / (2. * step);
                        }
                    }
                });
            }
        });
    })
    .is_err() as i32;
}

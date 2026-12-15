//! Native Laplace likelihood for the four-age, 100-haul RTMB example.
//! Hauls are independent given the five fixed parameters. Only the four
//! log weights in the same haul can contribute to a count's Hessian.
mod spectral;
mod simulate;
mod toy;
use spectral::{Mat, Spectrum};
use std::array::from_fn;

type V = [f64; 4];
type Fixed = [f64; 5];
type Modes = [V; 100];
const ZERO: Mat = [[0.; 4]; 4];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
fn chol(mut a: Mat, shift: f64) -> Option<Mat> {
    for i in 0..4 {
        a[i][i] += shift;
        for j in 0..=i {
            for k in 0..j {
                a[i][j] -= a[i][k] * a[j][k];
            }
            if i == j {
                if a[i][i] <= 0. || !a[i][i].is_finite() {
                    return None;
                }
                a[i][i] = a[i][i].sqrt();
            } else {
                a[i][j] /= a[j][j];
            }
        }
    }
    Some(a)
}
fn solve(l: &Mat, mut b: V) -> V {
    for i in 0..4 {
        for j in 0..i {
            b[i] -= l[i][j] * b[j];
        }
        b[i] /= l[i][i];
    }
    for i in (0..4).rev() {
        for j in i + 1..4 {
            b[i] -= l[j][i] * b[j];
        }
        b[i] /= l[i][i];
    }
    b
}

struct Model {
    p: [V; 100],       // age-specific contributions per unit weight
    dp: [[V; 3]; 100], // log P derivatives for g, z and log size SD
    total: V,
    mean: f64,
    prec: f64,
    obs: Vec<Vec<(usize, f64)>>,
}
impl Model {
    fn new([g, z, ls, mean, lw]: Fixed, counts: &[[f64; 100]; 100]) -> Self {
        let mut p = [[0.; 4]; 100];
        let mut dp = [[[0.; 4]; 3]; 100];
        let mut total = [0.; 4];
        let sd = ls.exp();
        for s in 0..100 {
            for a in 0..4 {
                let age = (a + 1) as f64;
                let v = ((s + 1) as f64 / age - g) / sd;
                p[s][a] =
                    (-z * age - 0.5 * v * v).exp() / (std::f64::consts::TAU.sqrt() * sd * age);
                dp[s][0][a] = v / sd;
                dp[s][1][a] = -age;
                dp[s][2][a] = v * v - 1.;
                total[a] += p[s][a];
            }
        }
        // All bins enter sum(F). Only positive counts enter sum(N log F).
        let obs = counts
            .iter()
            .map(|y| {
                y.iter()
                    .copied()
                    .enumerate()
                    .filter(|&(_, n)| n > 0.)
                    .collect()
            })
            .collect();
        Self {
            p,
            dp,
            total,
            mean,
            prec: (-2. * lw).exp(),
            obs,
        }
    }

    // The joint mode is always computed with the original Poisson curvature.
    fn joint(&self, u: &Modes, mut deriv: Option<&mut [Block]>) -> f64 {
        let mut value = 0.;
        for (i, ui) in u.iter().enumerate() {
            let w = ui.map(f64::exp);
            let d = ui.map(|x| x - self.mean);
            value += 0.5 * self.prec * dot(d, d) + dot(w, self.total);
            let mut g = from_fn(|a| self.prec * d[a] + w[a] * self.total[a]);
            let mut h = ZERO;
            for a in 0..4 {
                h[a][a] = self.prec + w[a] * self.total[a];
            }
            for &(s, n) in &self.obs[i] {
                let f = dot(w, self.p[s]);
                value -= n * f.ln();
                if deriv.is_some() {
                    let r: V = from_fn(|a| w[a] * self.p[s][a] / f);
                    for a in 0..4 {
                        g[a] -= n * r[a];
                        h[a][a] -= n * r[a];
                        for b in 0..4 {
                            h[a][b] += n * r[a] * r[b];
                        }
                    }
                }
            }
            if let Some(ref mut blocks) = deriv {
                blocks[i] = Block { g, h };
            }
        }
        value
    }

    // A common damping parameter for all 100 blocks follows TMB's smart
    // Newton search. A rejected trial never replaces the current mode.
    fn mode(&self, u: &mut Modes, blocks: &mut [Block]) -> Option<(f64, f64)> {
        let mut step = 1.0_f64;
        let mut trial = [[0.; 4]; 100];
        for _ in 0..150 {
            let value = self.joint(u, Some(blocks));
            let mg = blocks
                .iter()
                .flat_map(|b| b.g)
                .map(f64::abs)
                .fold(0., f64::max);
            if !value.is_finite() || !mg.is_finite() || mg > 1e60 {
                return None;
            }
            if mg < 1e-11 {
                return Some((value, mg));
            }
            let min_diag = blocks
                .iter()
                .flat_map(|b| (0..4).map(|a| b.h[a][a]))
                .fold(0., f64::min);
            step = 0.0001 + 0.9999 * step.sqrt();
            loop {
                if step < 1e-20 {
                    return None;
                }
                let t = 1. / step - 1.;
                if t <= -min_diag && min_diag < 0. {
                    step = step.min(1. / (1. - min_diag));
                } else {
                    let ok = blocks.iter().enumerate().all(|(i, b)| {
                        if let Some(l) = chol(b.h, t) {
                            let delta = solve(&l, b.g);
                            trial[i] = from_fn(|a| u[i][a] - delta[a]);
                            true
                        } else {
                            false
                        }
                    });
                    if ok {
                        let next = self.joint(&trial, None);
                        if next.is_finite() && next <= value + f64::EPSILON.sqrt() {
                            *u = trial;
                            break;
                        }
                    }
                }
                step = if step > 1e-10 {
                    0.9999 * (1. - (1. - step).sqrt())
                } else {
                    0.49995 * step
                };
            }
        }
        None
    }

    fn laplace(
        &self,
        i: usize,
        u: V,
        block: &Block,
        corrected: bool,
        grad: Option<&mut Fixed>,
    ) -> Option<f64> {
        let w = u.map(f64::exp);
        let mut b = block.h;
        let mut changes = Vec::new();
        if corrected {
            for &(s, n) in &self.obs[i] {
                let f = dot(self.p[s], w);
                // diag((F-N) r) + N r r' is already PSD when F >= N.
                if f >= n {
                    continue;
                }
                let r: V = from_fn(|a| self.p[s][a] * w[a] / f);
                let h: Mat = from_fn(|a| {
                    from_fn(|j| n * r[a] * r[j] + if a == j { (f - n) * r[a] } else { 0. })
                });
                let spec = Spectrum::new(h);
                let pos = spec.positive();
                for a in 0..4 {
                    for j in 0..4 {
                        b[a][j] += pos[a][j] - h[a][j];
                    }
                }
                if grad.is_some() {
                    changes.push((s, n, f, r, spec));
                }
            }
        }
        let l = chol(b, 0.)?;
        let true_l = if corrected { chol(block.h, 0.)? } else { l };
        let half_logdet = (0..4).map(|a| l[a][a].ln()).sum();
        let Some(grad) = grad else {
            return Some(half_logdet);
        };
        let inv: Mat = from_fn(|a| solve(&l, from_fn(|j| if a == j { 1. } else { 0. })));

        // Differentiate 1/2 log|B| with respect to each log x, x = P * exp(u).
        // Start with all unmodified terms, then replace only affected cells.
        let mut score = [[0.; 4]; 100];
        for (s, row) in score.iter_mut().enumerate() {
            *row = from_fn(|a| self.p[s][a] * w[a] * (1. + 0.5 * inv[a][a]));
        }
        for &(s, n) in &self.obs[i] {
            let f = dot(self.p[s], w);
            let r: V = from_fn(|a| self.p[s][a] * w[a] / f);
            let dd = logdet_share(&inv, r, n);
            for a in 0..4 {
                score[s][a] += dd[a] - n * r[a];
            }
        }
        for (s, n, f, r, spec) in changes {
            let pull = spec.adjoint(inv);
            let diff: Mat = from_fn(|a| from_fn(|j| pull[a][j] - inv[a][j]));
            let dd = logdet_share(&diff, r, n);
            for a in 0..4 {
                score[s][a] += 0.5 * f * r[a] * diff[a][a] + dd[a];
            }
        }

        // Implicit derivative of the mode uses the ORIGINAL Hessian, even
        // when the determinant was corrected. Subtract the mixed derivative.
        let d = u.map(|x| x - self.mean);
        let mut gu = d.map(|x| x * self.prec);
        for row in &score {
            for a in 0..4 {
                gu[a] += row[a];
            }
        }
        let v = solve(&true_l, gu);
        for (s, row) in score.iter_mut().enumerate() {
            for a in 0..4 {
                row[a] -= v[a] * self.p[s][a] * w[a];
            }
        }
        for &(s, n) in &self.obs[i] {
            let f = dot(self.p[s], w);
            let r: V = from_fn(|a| self.p[s][a] * w[a] / f);
            let avg = dot(r, v);
            for a in 0..4 {
                score[s][a] += n * r[a] * (v[a] - avg);
            }
        }
        for (s, row) in score.iter().enumerate() {
            for j in 0..3 {
                grad[j] += dot(*row, self.dp[s][j]);
            }
        }
        for a in 0..4 {
            grad[3] += self.prec * (v[a] - d[a]);
            grad[4] += 1. + self.prec * (2. * v[a] * d[a] - d[a] * d[a] - inv[a][a]);
        }
        Some(half_logdet)
    }
}

#[derive(Clone, Copy)]
struct Block {
    g: V,
    h: Mat,
}

// Contract d[N(rr' - diag(r))] with half the inverse determinant matrix
// (or its spectral pullback), where r = x/sum(x).
fn logdet_share(a: &Mat, r: V, n: f64) -> V {
    let q = from_fn(|i| 2. * dot(a[i], r) - a[i][i]);
    let avg = dot(q, r);
    from_fn(|i| 0.5 * n * r[i] * (q[i] - avg))
}

/// R .C buffers are in column-major order, one contiguous column per haul.
/// The caller supplies the Poisson log-factorial constant and starting modes.
/// On failure the NLL remains NaN, so nlminb can reject the trial point.
#[no_mangle]
pub unsafe extern "C" fn ridge_fish(
    par: *const Fixed,
    counts: *const [[f64; 100]; 100],
    constant: *const f64,
    corrected: *const i32,
    gradient: *const i32,
    modes: *mut Modes,
    out: *mut [f64; 7],
) {
    let (p, counts, u, out, rc, want, constant) = unsafe {
        (
            *par,
            &*counts,
            &mut *modes,
            &mut *out,
            *corrected != 0,
            *gradient != 0,
            *constant,
        )
    };
    out.fill(f64::NAN);
    let model = Model::new(p, counts);
    let mut blocks = vec![
        Block {
            g: [0.; 4],
            h: ZERO
        };
        100
    ];
    let Some((joint, mg)) = model.mode(u, &mut blocks) else {
        return;
    };
    // Gaussian constants cancel the Laplace normalization.
    let mut value = joint + 400. * p[4] + constant;
    let mut grad = [0.; 5];
    for i in 0..100 {
        let Some(ld) = model.laplace(i, u[i], &blocks[i], rc, want.then_some(&mut grad)) else {
            return;
        };
        value += ld;
    }
    out[0] = value;
    out[1..6].copy_from_slice(&grad);
    out[6] = mg;
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn solve_spd_and_reject_singular() {
        let a = [
            [4., 1., 0., 0.],
            [1., 3., 0., 0.],
            [0., 0., 5., 1.],
            [0., 0., 1., 2.],
        ];
        let x = [2., 1., 3., -4.];
        let y = solve(&chol(a, 0.).unwrap(), a.map(|row| dot(row, x)));
        for i in 0..4 {
            assert!((x[i] - y[i]).abs() < 1e-12);
        }
        assert!(chol(ZERO, 0.).is_none());
    }
}

// Alaska sablefish case study, SPoRC 1.1.1, SPoRC_rtmb.R:528–589 and 787–815.
// The objective is differentiated in reverse, one release cohort at a time.
// All indices in this module are zero-based.
const REG: usize = 5;
const AGES: usize = 30;
const YRS: usize = 62;
const SEX: usize = 2;
const STEPS: usize = 15;
const G: usize = 3;
const SHEDDING: f64 = 0.02;
const INITIAL_MORTALITY: f64 = 0.1;
type State = [[f64; REG]; AGES * SEX];
const EMPTY: State = [[0.; REG]; AGES * SEX];

pub struct TagResult {
    pub nll: f64,
    pub df: Vec<f64>,
    pub dm: Vec<f64>,
    pub dr: [f64; 2],
    pub dt: f64,
}

// Simultaneous log gamma and digamma for positive arguments. Apply the
// recurrence first, then Stirling's series through the B14 term.
#[inline]
fn log_gamma_psi(mut x: f64) -> (f64, f64) {
    if !(x > 0.0) {
        return (f64::NAN, f64::NAN);
    }
    let mut prod = 1.0_f64;
    let mut recip = 0.;
    while x < 10.0 {
        prod *= x;
        recip += 1.0 / x;
        x += 1.0;
    }
    let l = x.ln();
    let u = 1. / x;
    let w = u * u;
    let c = 1. / 12.
        + w * (-1. / 360.
            + w * (1. / 1260.
                + w * (-1. / 1680. + w * (1. / 1188. + w * (-691. / 360360. + w / 156.)))));
    let d = 1. / 12.
        + w * (-1. / 120.
            + w * (1. / 252.
                + w * (-1. / 240. + w * (1. / 132. + w * (-691. / 32760. + w / 12.)))));
    (
        (x - 0.5) * l - x + 0.9189385332046727 + u * c - prod.ln(),
        l - 0.5 * u - w * d - recip,
    )
}

#[inline]
fn age_block(a: usize) -> usize {
    (a >= 6) as usize + (a >= 15) as usize
}

#[derive(Clone, Copy)]
struct Count {
    x: f64,
    norm: f64,
    grad: f64,
}
struct NegBin {
    size: f64,
    log_size: f64,
    lg: f64,
    psi: f64,
}
impl NegBin {
    #[inline]
    fn count(&self, x: f64) -> Count {
        let (lg, psi) = log_gamma_psi(x + self.size);
        Count {
            x,
            norm: self.lg - lg + log_gamma_psi(x + 1.).0,
            grad: self.psi - psi,
        }
    }

    // Non-integer recapture counts. The vignette's variance is
    // mu + mu^2 / size. Return the negative log likelihood score in mu.
    #[inline]
    fn score(&self, x: f64, mu: f64, empty: Count, out: &mut TagResult) -> f64 {
        let k = self.size;
        let obs = if x == empty.x { empty } else { self.count(x) };
        let log_sum = (mu + k).ln();
        let log_ratio = log_sum - self.log_size;
        let q = (x + k) / (mu + k);
        out.nll += obs.norm + k * log_ratio + x * (log_sum - mu.ln());
        out.dt += obs.grad + log_ratio + q - 1.;
        q - x / mu
    }
}

// Movement input is [source,destination,age block] in R column-major order.
// f and Fixed_natmort are [region,year,age,sex] in the same convention.
pub fn tags(
    data: &crate::Inputs,
    f: &[f64],
    movement: &[f64],
    reporting: &[f64],
    theta: f64,
) -> TagResult {
    let indicator = data.get("tag_release_indicator");
    let n = indicator.len() / 2;
    let released = data.get("Tagged_Fish");
    let observed = data.get("TagObsPooled");
    let natural = data.get("Fixed_natmort");
    let eps = data.get("addtotag")[0];
    let mut out = TagResult {
        nll: 0.,
        df: vec![0.; f.len()],
        dm: vec![0.; movement.len()],
        dr: [0.; 2],
        dt: 0.,
    };
    let (lg, psi) = log_gamma_psi(theta);
    let dist = NegBin {
        size: theta,
        log_size: theta.ln(),
        lg,
        psi,
    };
    // A pseudocount is added to *every* cell before pooling by sex and
    // movement age block. The R input builder has done this for observations.
    let offset = [12, 18, 30].map(|n| (0..n).fold(0., |sum, _| sum + eps));
    // Most observations consist solely of this pseudocount. Evaluate their
    // gamma and digamma terms once per pool and parameter vector.
    let empty = offset.map(|x| dist.count(x));
    let mut m = [[[0.; REG]; REG]; G];
    let mut dm = m;
    for b in 0..G {
        for j in 0..REG {
            for r in 0..REG {
                m[b][j][r] = movement[j + REG * (r + REG * b)];
            }
        }
    }

    // Reuse capture and survival factors across all cohorts. Slots YRS..2*YRS
    // use half a year of total mortality in the release year. SPoRC leaves
    // the numerator F unscaled in the capture factor, including in that year.
    let mut survive = vec![EMPTY; 2 * YRS];
    let mut capture = vec![EMPTY; 2 * YRS];
    let mut ds = vec![EMPTY; 2 * YRS];
    let mut dc = vec![EMPTY; 2 * YRS];
    for t in 0..2 * YRS {
        let y = t % YRS;
        let frac = if t >= YRS { 0.5 } else { 1. };
        let p = reporting[(y >= 35) as usize];
        for i in 0..AGES * SEX {
            for r in 0..REG {
                let k = r + REG * (y + YRS * i);
                let z = frac * (f[k] + natural[k] + SHEDDING);
                survive[t][i][r] = (-z).exp();
                capture[t][i][r] = p * f[k] * (1. - survive[t][i][r]) / z;
            }
        }
    }
    let mut avail = vec![EMPTY; STEPS];
    let mut before_move = vec![EMPTY; STEPS];
    let mut scores = [[[0.; REG]; G]; STEPS];
    let live_fraction = (-INITIAL_MORTALITY).exp();
    for c in 0..n {
        let tr = indicator[c] as usize - 1;
        let ty = indicator[c + n] as usize - 1;
        let steps = STEPS.min(YRS - ty);
        avail[0] = EMPTY;
        for i in 0..AGES * SEX {
            avail[0][i][tr] = released[c + n * i] * live_fraction;
        }
        scores[0] = [[0.; REG]; G];
        for h in 0..steps {
            if h > 0 {
                let prev = ty + h - 1 + if h == 1 { YRS } else { 0 };
                for s in 0..SEX {
                    // After h transitions ages below h are empty. Age 30
                    // retains survivors of the previous plus group.
                    for a in h..AGES {
                        let i = a + AGES * s;
                        let b = age_block(a);
                        let mut row = [0.; REG];
                        for j in 0..REG {
                            let mut v = avail[h - 1][i - 1][j] * survive[prev][i - 1][j];
                            if a == AGES - 1 {
                                v += avail[h - 1][i][j] * survive[prev][i][j];
                            }
                            before_move[h][i][j] = v;
                            for r in 0..REG {
                                row[r] += v * m[b][j][r];
                            }
                        }
                        avail[h][i] = row;
                    }
                }
            }
            if h == 0 && steps > 1 {
                continue;
            }
            let t = ty + h + if h == 0 { YRS } else { 0 };
            let mut means = offset.map(|x| [x; REG]);
            for s in 0..SEX {
                for a in h..AGES {
                    let i = a + AGES * s;
                    let b = age_block(a);
                    for r in 0..REG {
                        means[b][r] += avail[h][i][r] * capture[t][i][r];
                    }
                }
            }
            for b in 0..G {
                for r in 0..REG {
                    let idx = h + STEPS * (c + n * (r + REG * b));
                    scores[h][b][r] = dist.score(observed[idx], means[b][r], empty[b], &mut out);
                    if steps == 1 {
                        // SPoRC 1.1.1 literally indexes 2:1 in 2021. Match
                        // both the release year and empty second slot.
                        dist.score(observed[idx + 1], offset[b], empty[b], &mut out);
                    }
                }
            }
        }

        // Reverse the cohort recursion. The adjoint from older ages first
        // combines with the current recapture score, then traverses the
        // transpose of the movement operation and the survival calculation.
        let mut adj = EMPTY;
        for h in (0..steps).rev() {
            let t = ty + h + if h == 0 { YRS } else { 0 };
            let mut back = EMPTY;
            for s in 0..SEX {
                for a in h..AGES {
                    let i = a + AGES * s;
                    let b = age_block(a);
                    for r in 0..REG {
                        let g = scores[h][b][r];
                        dc[t][i][r] += g * avail[h][i][r];
                        adj[i][r] += g * capture[t][i][r];
                    }
                    if h == 0 {
                        continue;
                    }
                    let prev = ty + h - 1 + if h == 1 { YRS } else { 0 };
                    for j in 0..REG {
                        let v = before_move[h][i][j];
                        let mut dv = 0.;
                        for r in 0..REG {
                            dm[b][j][r] += v * adj[i][r];
                            dv += m[b][j][r] * adj[i][r];
                        }
                        back[i - 1][j] = dv * survive[prev][i - 1][j];
                        ds[prev][i - 1][j] += dv * avail[h - 1][i - 1][j];
                        if a == AGES - 1 {
                            back[i][j] = dv * survive[prev][i][j];
                            ds[prev][i][j] += dv * avail[h - 1][i][j];
                        }
                    }
                }
            }
            adj = back;
        }
    }
    for t in 0..2 * YRS {
        let y = t % YRS;
        let frac = if t >= YRS { 0.5 } else { 1. };
        let block = (y >= 35) as usize;
        let p = reporting[block];
        for i in 0..AGES * SEX {
            for r in 0..REG {
                let k = r + REG * (y + YRS * i);
                let z = frac * (f[k] + natural[k] + SHEDDING);
                let s = survive[t][i][r];
                let u = (1. - s) / z;
                let du = (s - u) / z;
                out.dr[block] += dc[t][i][r] * f[k] * u;
                out.df[k] += dc[t][i][r] * p * (u + frac * f[k] * du) - ds[t][i][r] * frac * s;
            }
        }
    }
    for b in 0..G {
        for j in 0..REG {
            for r in 0..REG {
                out.dm[j + REG * (r + REG * b)] = dm[b][j][r];
            }
        }
    }
    out
}

//! Joint-sex multinomial compositions for the SPoRC 1.1.1 spatial sablefish case.
//! Arrays retain R's column-major order. Each active region has one likelihood
//! across both sexes, including the offset for the observed composition.

use crate::Inputs;

const REGIONS: usize = 5;
const YEARS: usize = 62;
const RY: usize = REGIONS * YEARS;
const AGES: usize = 30;
const BINS: usize = 30; // Both observed ages and observed lengths
const SEXES: usize = 2;
const FLEETS: usize = 2;

pub struct Comps {
    pub fish_age: f64,
    pub fish_len: f64,
    pub survey_age: f64,
    pub dc: Vec<f64>,
    pub ds: Vec<f64>,
}

// The two matrices have opposite orientations in the R model:
// expected age row %*% AgeingError, and SizeAgeTrans %*% catch column.
#[derive(Clone, Copy)]
enum Transform<'a> {
    Age(&'a [f64]),
    Length(&'a [f64]),
}

impl<'a> Transform<'a> {
    // For a given observed bin, return coefficients indexed by true age.
    #[inline]
    fn coefficients(self, ry: usize, sex: usize, bin: usize) -> (&'a [f64], usize) {
        match self {
            Self::Age(m) => (&m[ry / REGIONS + YEARS * AGES * bin..], YEARS),
            Self::Length(m) => (&m[ry + RY * (bin + BINS * AGES * sex)..], RY * BINS),
        }
    }
}

struct Samples<'a> {
    used: &'a [f64],
    obs: &'a [f64],
    iss: &'a [f64],
    wt: &'a [f64],
    transform: Transform<'a>,
}

impl Samples<'_> {
    fn evaluate(&self, x: &[f64], dx: &mut [f64], eps: f64) -> f64 {
        let mut nll = 0.0;
        for fleet in 0..FLEETS {
            for year in 0..YEARS {
                let mut active = 0;
                for region in 0..REGIONS {
                    let ry = region + REGIONS * year;
                    if self.used[ry + RY * fleet] != 1.0 {
                        continue;
                    }
                    // Get_Comp_Likelihoods filters Exp and Obs, then indexes
                    // ISS and weight by the retained row number and sex 1.
                    let sample = active + REGIONS * year + RY * SEXES * fleet;
                    let ess = self.iss[sample] * self.wt[sample];
                    active += 1;
                    if ess == 0.0 {
                        continue;
                    }

                    let mut pred = [0.0; BINS * SEXES];
                    let mut obs = [0.0; BINS * SEXES];
                    for sex in 0..SEXES {
                        let group = sex + SEXES * fleet;
                        let input = ry + RY * AGES * group;
                        let mut numbers = [0.0; AGES];
                        for (a, value) in numbers.iter_mut().enumerate() {
                            *value = x[input + RY * a];
                        }
                        for bin in 0..BINS {
                            let i = bin + BINS * sex;
                            obs[i] = self.obs[ry + RY * (bin + BINS * group)];
                            let (row, stride) = self.transform.coefficients(ry, sex, bin);
                            // The initial SPoRC normalization by total numbers
                            // cancels when the transformed bins are normalized.
                            for a in 0..AGES {
                                pred[i] += numbers[a] * row[stride * a];
                            }
                        }
                    }

                    let total: f64 = pred.iter().sum();
                    let observed: f64 = obs.iter().sum();
                    let mut adj = [0.0; BINS * SEXES];
                    let mut mean_adj = 0.0;
                    for i in 0..pred.len() {
                        let p = pred[i] / total;
                        let q = obs[i] / observed + eps;
                        let ratio = q / (p + eps);
                        nll += ess * q * ratio.ln();
                        adj[i] = -ess * ratio;
                        mean_adj += p * adj[i];
                    }
                    // Pull the score back through normalization and the
                    // corresponding age-error or size-at-age transformation.
                    for sex in 0..SEXES {
                        let input = ry + RY * AGES * (sex + SEXES * fleet);
                        let mut gradient = [0.0; AGES];
                        for bin in 0..BINS {
                            let d = (adj[bin + BINS * sex] - mean_adj) / total;
                            let (row, stride) = self.transform.coefficients(ry, sex, bin);
                            for a in 0..AGES {
                                gradient[a] += d * row[stride * a];
                            }
                        }
                        for a in 0..AGES {
                            dx[input + RY * a] += gradient[a];
                        }
                    }
                }
            }
        }
        nll
    }
}

pub fn compositions(data: &Inputs, catch: &[f64], survey: &[f64]) -> Comps {
    let eps = data.get("addtocomp")[0];
    let ageing = Transform::Age(data.get("AgeingError"));
    let mut dc = vec![0.0; catch.len()];
    let mut ds = vec![0.0; survey.len()];
    let fish_age = Samples {
        used: data.get("UseFishAgeComps"),
        obs: data.get("ObsFishAgeComps"),
        iss: data.get("ISS_FishAgeComps"),
        wt: data.get("Wt_FishAgeComps"),
        transform: ageing,
    }
    .evaluate(catch, &mut dc, eps);
    let fish_len = Samples {
        used: data.get("UseFishLenComps"),
        obs: data.get("ObsFishLenComps"),
        iss: data.get("ISS_FishLenComps"),
        wt: data.get("Wt_FishLenComps"),
        transform: Transform::Length(data.get("SizeAgeTrans")),
    }
    .evaluate(catch, &mut dc, eps);
    let survey_age = Samples {
        used: data.get("UseSrvAgeComps"),
        obs: data.get("ObsSrvAgeComps"),
        iss: data.get("ISS_SrvAgeComps"),
        wt: data.get("Wt_SrvAgeComps"),
        transform: ageing,
    }
    .evaluate(survey, &mut ds, eps);
    Comps {
        fish_age,
        fish_len,
        survey_age,
        dc,
        ds,
    }
}

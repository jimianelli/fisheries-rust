//! Paired fish-size simulations. A seed identifies a complete data set.
//! No shared RNG state, so worker count and fit order cannot change a draw.
use super::{dot, Fixed, Model, Modes};

type Counts = [[f64; 100]; 100];

struct Stream {
    seed: u64,
    index: u64,
}

impl Stream {
    fn new(seed: i32) -> Self {
        Self {
            seed: (seed as u32 as u64) << 32,
            index: 0,
        }
    }

    // SplitMix64 in counter form. Each seed gets a disjoint block of
    // 2^32 inputs to the mixing permutation. Use open-interval midpoints.
    fn uniform(&mut self) -> f64 {
        if self.index >= 1u64 << 32 {
            return f64::NAN;
        }
        let mut x = (self.seed | self.index).wrapping_mul(0x9e3779b97f4a7c15);
        self.index += 1;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        x ^= x >> 31;
        ((x >> 12) as f64 + 0.5) / 4503599627370496.0
    }

    fn normal_pair(&mut self) -> [f64; 2] {
        // Box-Muller transform.
        let radius = (-2.0 * self.uniform().ln()).sqrt();
        let (sin, cos) = (std::f64::consts::TAU * self.uniform()).sin_cos();
        [radius * cos, radius * sin]
    }

    fn poisson(&mut self, mut lambda: f64) -> f64 {
        if !lambda.is_finite() || lambda < 0.0 {
            return f64::NAN;
        }
        // Knuth sampling. Split large rates into independent Poisson
        // increments to keep each exponential well clear of underflow.
        let mut count = 0.0;
        while lambda > 0.0 {
            let rate = lambda.min(30.0);
            let threshold = (-rate).exp();
            let mut product = self.uniform();
            while product > threshold {
                count += 1.0;
                product *= self.uniform();
            }
            if !product.is_finite() {
                return f64::NAN;
            }
            lambda -= rate;
        }
        count
    }
}

fn generate(p: Fixed, seed: i32, counts: &mut Counts, logw: &mut Modes) {
    let mut stream = Stream::new(seed);
    counts.fill([0.0; 100]);
    let model = Model::new(p, counts);
    let sd = p[4].exp();
    for haul in logw.iter_mut() {
        for pair in haul.chunks_exact_mut(2) {
            pair.copy_from_slice(&stream.normal_pair().map(|x| p[3] + sd * x));
        }
    }
    for (row, u) in counts.iter_mut().zip(logw) {
        let weights = u.map(f64::exp);
        for (y, prob) in row.iter_mut().zip(&model.p) {
            *y = stream.poisson(dot(*prob, weights));
        }
    }
}

/// R .C interface. Supply five fixed parameters on the fitted scale, one
/// positive integer seed, and double buffers of 10,000 and 400 elements.
/// Both output matrices have hauls in columns, as in reference.R.
#[no_mangle]
pub unsafe extern "C" fn ridge_simulate(
    p: *const Fixed,
    seed: *const i32,
    counts: *mut Counts,
    logw: *mut Modes,
) {
    unsafe { generate(*p, *seed, &mut *counts, &mut *logw) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_controls_both_outputs() {
        let p = [15.0, 1.0, 4.0f64.ln(), 2.0, 2.0f64.ln()];
        let mut y = [[0.0; 100]; 100];
        let mut u = [[0.0; 4]; 100];
        generate(p, 260001, &mut y, &mut u);
        let (y0, u0) = (y, u);
        generate(p, 260002, &mut y, &mut u);
        assert!(y != y0 && u != u0);
        generate(p, 260001, &mut y, &mut u);
        assert!(y == y0 && u == u0);
        assert!(y.iter().flatten().all(|x| *x >= 0.0 && x.fract() == 0.0));
    }

    #[test]
    fn normal_and_poisson_moments() {
        let mut stream = Stream::new(123);
        let n = 100_000;
        let samples = (0..n)
            .flat_map(|_| stream.normal_pair())
            .collect::<Vec<_>>();
        let mean = samples.iter().sum::<f64>() / samples.len() as f64;
        let second = samples.iter().map(|x| x * x).sum::<f64>() / samples.len() as f64;
        assert!(mean.abs() < 0.015 && (second - 1.0).abs() < 0.02);
        assert_eq!(stream.poisson(0.0), 0.0);
        for lambda in [0.05, 1.0, 73.0] {
            let (mut sum, mut sq) = (0.0, 0.0);
            for _ in 0..n {
                let d = stream.poisson(lambda) - lambda;
                sum += d;
                sq += d * d;
            }
            let n = n as f64;
            assert!((sum / n).abs() < 6.0 * (lambda / n).sqrt());
            assert!((sq / n - lambda).abs() < 6.0 * ((lambda + 2.0 * lambda * lambda) / n).sqrt());
        }
    }
}

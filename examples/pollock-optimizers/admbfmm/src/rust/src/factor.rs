// Implicit unit lower triangle and separate diagonal of H = L D Lᵀ.
// Work arrays are allocated once per fit.
pub(super) struct Factor {
    lower: Vec<f64>,
    diag: Vec<f64>,
    dmin: f64,
    v: Vec<f64>,
    w: Vec<f64>,
    b: Vec<f64>,
}

fn offset(row: usize) -> usize {
    row * row.saturating_sub(1) / 2
}

impl Factor {
    pub fn identity(n: usize) -> Result<Self, &'static str> {
        let len = n.checked_mul(n - 1).ok_or("dimension overflow")? / 2;
        let mut lower = Vec::new();
        lower
            .try_reserve_exact(len)
            .map_err(|_| "cannot allocate dense factor")?;
        lower.resize(len, 0.0);
        Ok(Self {
            lower,
            diag: vec![1.0; n],
            dmin: 1.0,
            v: vec![0.0; n],
            w: vec![0.0; n],
            b: vec![0.0; n],
        })
    }

    fn forward(&mut self) {
        for (i, value) in self.v.iter().enumerate() {
            let mut z = *value;
            for (l, w) in self.lower[offset(i)..offset(i) + i].iter().zip(&self.w) {
                z -= l * w;
            }
            self.w[i] = z;
        }
    }

    // newfmin.cpp label21: solve H p = -g in the same summation order.
    pub fn solve(&mut self, g: &[f64], p: &mut [f64]) {
        for (v, a) in self.v.iter_mut().zip(g) {
            *v = -a;
        }
        self.forward();
        self.b.fill(0.0);
        for i in (0..p.len()).rev() {
            let q = self.w[i] / self.diag[i] - self.b[i];
            p[i] = q;
            for (s, l) in self.b.iter_mut().zip(&self.lower[offset(i)..offset(i) + i]) {
                *s += l * q;
            }
        }
    }

    // Labels 50–70: keep both update branches, including the pivot safeguard.
    pub fn update(&mut self, old: &[f64], new: &[f64], length: f64, slope: f64, delta: f64) {
        let (z, first, second) = if delta + length * slope > 0.0 {
            let t = length / (delta - length * slope);
            (delta * t - 1.0, 1.0 / (t * delta * delta), -t)
        } else {
            (-1.0, 1.0 / (length * delta), 1.0 / slope)
        };
        for ((v, a), b) in self.v.iter_mut().zip(old).zip(new) {
            *v = z * a + b;
        }
        self.rank_one(first);
        self.v.copy_from_slice(old);
        self.rank_one(second);
    }

    fn rank_one(&mut self, mut sigma: f64) {
        self.forward();
        for ((d, w), b) in self.diag.iter_mut().zip(&self.w).zip(&mut self.b) {
            *d += sigma * w * w;
            if *d <= 0.0 {
                *d = self.dmin;
            }
            self.dmin = self.dmin.min(*d);
            *b = w * sigma / *d;
            sigma -= *b * *b * *d;
        }
        for (i, v) in self.v.iter_mut().enumerate().skip(1) {
            let row = &mut self.lower[offset(i)..offset(i) + i];
            for ((l, w), b) in row.iter_mut().zip(&self.w).zip(&self.b) {
                *v -= *l * w;
                *l += b * *v;
            }
        }
    }
}

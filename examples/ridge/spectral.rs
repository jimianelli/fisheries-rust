//! Spectral positive part of one symmetric, four-age observation Hessian.
//! Keep the eigensystem for the backward pass through the log determinant.

pub type Mat = [[f64; 4]; 4];

pub struct Spectrum {
    d: [f64; 4],
    // Rows of q are orthonormal eigenvectors, so H = q' diag(d) q.
    q: Mat,
}

// One Jacobi rotation. Choose the smaller rotation and form the tangent
// from a ratio bounded by one, even for widely separated diagonal entries.
#[inline(always)]
fn rotate(h: &mut Mat, q: &mut Mat, i: usize, j: usize) -> bool {
    let b = h[i][j];
    if b.abs() <= f64::EPSILON * h[i][i].abs().min(h[j][j].abs()) {
        return false;
    }
    let delta = (h[j][j] - h[i][i]) * 0.5;
    let t = if delta.abs() > b.abs() {
        let r = b / delta;
        r / (1.0 + (1.0 + r * r).sqrt())
    } else {
        let r = delta / b;
        1.0 / (r + (1.0 + r * r).sqrt().copysign(r))
    };
    let c = 1.0 / (1.0 + t * t).sqrt();
    let s = t * c;
    h[i][i] -= t * b;
    h[j][j] += t * b;
    h[i][j] = 0.0;
    h[j][i] = 0.0;
    for k in 0..4 {
        if k != i && k != j {
            let (x, y) = (h[i][k], h[j][k]);
            h[i][k] = c * x - s * y;
            h[j][k] = s * x + c * y;
            h[k][i] = h[i][k];
            h[k][j] = h[j][k];
        }
        let (x, y) = (q[i][k], q[j][k]);
        q[i][k] = c * x - s * y;
        q[j][k] = s * x + c * y;
    }
    true
}

// Divided difference of max(x, 0). Handle repeated eigenvalues without
// subtracting nearly equal numbers. At the kink choose the midpoint slope.
fn slope(x: f64, y: f64) -> f64 {
    let a = x.max(y);
    let b = x.min(y);
    if a == 0.0 && b == 0.0 {
        0.5
    } else if b >= 0.0 {
        1.0
    } else if a <= 0.0 {
        0.0
    } else {
        a / (a - b)
    }
}

impl Spectrum {
    pub fn new(mut h: Mat) -> Self {
        let mut q = [[0.0; 4]; 4];
        for i in 0..4 {
            q[i][i] = 1.0;
        }
        for _ in 0..12 {
            let mut changed = false;
            for i in 0..3 {
                for j in i + 1..4 {
                    changed |= rotate(&mut h, &mut q, i, j);
                }
            }
            if !changed {
                break;
            }
        }
        Self {
            d: std::array::from_fn(|i| h[i][i]),
            q,
        }
    }

    pub fn positive(&self) -> Mat {
        let mut result = [[0.0; 4]; 4];
        for k in 0..4 {
            if self.d[k] > 0.0 {
                for i in 0..4 {
                    let a = self.d[k] * self.q[k][i];
                    for j in 0..=i {
                        result[i][j] += a * self.q[k][j];
                        result[j][i] = result[i][j];
                    }
                }
            }
        }
        result
    }

    /// The spectral derivative is self-adjoint on symmetric matrices.
    /// In the eigenbasis, each entry of the weight gets its own slope.
    pub fn adjoint(&self, weight: Mat) -> Mat {
        let mut result = [[0.0; 4]; 4];
        for k in 0..4 {
            if self.d[k] < 0.0 {
                continue;
            }
            let v = self.q[k];
            let wv: [f64; 4] = weight.map(|row| dot(row, v));
            let mut u = [0.0; 4];
            for l in 0..4 {
                if l > k && self.d[l] >= 0.0 {
                    continue; // this pair is counted from the other eigenvector
                }
                let mut a = slope(self.d[k], self.d[l]) * dot(self.q[l], wv);
                if k == l {
                    a *= 0.5;
                }
                for i in 0..4 {
                    u[i] += a * self.q[l][i];
                }
            }
            for i in 0..4 {
                for j in 0..=i {
                    result[i][j] += v[i] * u[j] + u[i] * v[j];
                    result[j][i] = result[i][j];
                }
            }
        }
        result
    }
}

#[inline]
fn dot(x: [f64; 4], y: [f64; 4]) -> f64 {
    x[0] * y[0] + x[1] * y[1] + x[2] * y[2] + x[3] * y[3]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(f: impl Fn(usize, usize) -> f64) -> Mat {
        std::array::from_fn(|i| std::array::from_fn(|j| f(i, j)))
    }

    fn close(x: Mat, y: Mat, tol: f64) {
        for i in 0..4 {
            for j in 0..4 {
                assert!((x[i][j] - y[i][j]).abs() < tol, "({i},{j}): {x:?} vs {y:?}");
            }
        }
    }

    // Orthogonal change of basis using a normalized Hadamard matrix.
    fn rotated(d: [f64; 4]) -> Mat {
        let q = matrix(|i, j| {
            if (i & j).count_ones() % 2 == 0 {
                0.5
            } else {
                -0.5
            }
        });
        matrix(|i, j| (0..4).map(|k| d[k] * q[i][k] * q[j][k]).sum())
    }

    #[test]
    fn repeated_and_mixed_eigenvalues() {
        let w = matrix(|i, j| ((i + 2) * (j + 2)) as f64 / 16.0);
        for d in [
            [-2., -2., 1., 1.],
            [-5., 0.2, -3., -4.],
            [1., 2., -3., 4.],
            [2.; 4],
            [-1.; 4],
        ] {
            let h = rotated(d);
            let s = Spectrum::new(h);
            close(s.positive(), rotated(d.map(|x| x.max(0.0))), 1e-14);
            let shifted = |t: f64| Spectrum::new(matrix(|i, j| h[i][j] + t * w[i][j])).positive();
            let (plus, minus) = (shifted(1e-5), shifted(-1e-5));
            close(
                s.adjoint(w),
                matrix(|i, j| (plus[i][j] - minus[i][j]) / 2e-5),
                1e-9,
            );
        }
    }

    #[test]
    fn tiny_and_zero_eigenvalues() {
        let d = [0., 0., -3e-100, 1e-100];
        let s = Spectrum::new(matrix(|i, j| if i == j { d[i] } else { 0. }));
        let expected = [
            [0.5, 0.5, 0., 1.],
            [0.5, 0.5, 0., 1.],
            [0., 0., 0., 0.25],
            [1., 1., 0.25, 1.],
        ];
        close(s.adjoint([[1.; 4]; 4]), expected, 1e-15);
    }
}

//! Small scalar reverse-mode tape. Constants share a discarded adjoint at 0.
//! Each worker evaluating a Hessian column reuses its own tape storage.
use std::cell::RefCell;
use std::ops::{Add, Div, Mul, Neg, Sub};
#[derive(Clone, Copy, Default)]
pub struct V {
    pub v: f64,
    i: u32,
}
struct Edge {
    a: u32,
    b: u32,
    da: f64,
    db: f64,
}
thread_local! { static TAPE:RefCell<Vec<Edge>>=const {RefCell::new(Vec::new())}; }
pub const ZERO: V = V { v: 0., i: 0 };
pub fn c(v: f64) -> V {
    V { v, i: 0 }
}
#[inline(always)]
fn node(v: f64, a: u32, b: u32, da: f64, db: f64) -> V {
    TAPE.with(|t| {
        let mut t = t.borrow_mut();
        t.push(Edge { a, b, da, db });
        V {
            v,
            i: t.len() as u32,
        }
    })
}
pub fn begin(x: &[f64]) -> Vec<V> {
    TAPE.with(|t| t.borrow_mut().clear());
    x.iter().map(|&v| node(v, 0, 0, 0., 0.)).collect()
}
pub fn reverse(n: usize, loss: V, seeds: &[(&[V], &[f64])]) -> Vec<f64> {
    TAPE.with(|t| {
        let t = t.borrow();
        let mut g = vec![0.; t.len() + 1];
        g[loss.i as usize] = 1.;
        for &(vs, ds) in seeds {
            assert_eq!(vs.len(), ds.len());
            for (v, &d) in vs.iter().zip(ds) {
                g[v.i as usize] += d;
            }
        }
        for (i, e) in t.iter().enumerate().skip(n).rev() {
            let z = g[i + 1];
            g[e.a as usize] += e.da * z;
            g[e.b as usize] += e.db * z;
        }
        g[1..=n].to_vec()
    })
}
impl V {
    #[inline(always)]
    fn binary(self, b: V, v: f64, da: f64, db: f64) -> V {
        if self.i | b.i == 0 {
            c(v)
        } else {
            node(v, self.i, b.i, da, db)
        }
    }
    pub fn unary(self, v: f64, d: f64) -> V {
        self.binary(ZERO, v, d, 0.)
    }
    pub fn exp(self) -> V {
        let v = self.v.exp();
        self.unary(v, v)
    }
    pub fn ln(self) -> V {
        self.unary(self.v.ln(), 1. / self.v)
    }
    pub fn sqrt(self) -> V {
        let v = self.v.sqrt();
        self.unary(v, 0.5 / v)
    }
    pub fn logistic(self) -> V {
        let v = 1. / (1. + (-self.v).exp());
        self.unary(v, v * (1. - v))
    }
}
impl Add for V {
    type Output = V;
    fn add(self, b: V) -> V {
        self.binary(b, self.v + b.v, 1., 1.)
    }
}
impl Sub for V {
    type Output = V;
    fn sub(self, b: V) -> V {
        self.binary(b, self.v - b.v, 1., -1.)
    }
}
impl Mul for V {
    type Output = V;
    fn mul(self, b: V) -> V {
        self.binary(b, self.v * b.v, b.v, self.v)
    }
}
impl Div for V {
    type Output = V;
    fn div(self, b: V) -> V {
        let v = self.v / b.v;
        self.binary(b, v, 1. / b.v, -v / b.v)
    }
}
impl Neg for V {
    type Output = V;
    fn neg(self) -> V {
        self.unary(-self.v, -1.)
    }
}
impl Mul<f64> for V {
    type Output = V;
    fn mul(self, b: f64) -> V {
        self.unary(self.v * b, b)
    }
}
impl Add<f64> for V {
    type Output = V;
    fn add(self, b: f64) -> V {
        V {
            v: self.v + b,
            ..self
        }
    }
}
impl Sub<f64> for V {
    type Output = V;
    fn sub(self, b: f64) -> V {
        self + (-b)
    }
}

// Port of src/linad99/newfmin.cpp (ADMB Foundation, 2009–2012,
// extensively modified by David Fournier). See LICENSE.txt for BSD terms.
//! ADMB's full-memory quasi-Newton optimizer for smooth, unconstrained problems.
//! Supply the objective and fill every element of the analytic gradient.
//! Each solve owns all workspace. The lower triangle costs O(n²) memory.
//!
//! ```
//! use admb_fmm::{minimize, Control, Status};
//! let fit = minimize(&[0.0], Control::default(), |x, g| {
//!     g[0] = 2.0 * (x[0] - 3.0);
//!     (x[0] - 3.0).powi(2)
//! }).unwrap();
//! assert_eq!(fit.status, Status::Converged);
//! assert!((fit.par[0] - 3.0).abs() < 1e-4);
//! ```
mod factor;
#[cfg(feature = "r-api")]
mod ffi;
use factor::Factor;

/// Defaults follow the ADMB model driver, including the initial evaluation.
#[derive(Clone, Copy, Debug)]
pub struct Control {
    /// Maximum absolute gradient component at convergence.
    pub crit: f64,
    /// Initial predicted decrease. Zero selects the initial objective, floored
    /// to one if nonpositive. Negative values scale its absolute value.
    pub dfn: f64,
    /// Minimum absolute change over ten accepted values after iteration 15.
    pub min_improve: f64,
    /// Total objective/gradient pair budget, including the starting point.
    pub eval_max: usize,
    /// Maximum number of search directions.
    pub iter_max: usize,
    /// ADMB imax. Stop when the trial count in a line search exceeds this.
    pub imax: usize,
}

impl Default for Control {
    fn default() -> Self {
        Self {
            crit: 1e-4,
            dfn: 0.01,
            min_improve: 0.0,
            eval_max: 1001,
            iter_max: 1000,
            imax: 30,
        }
    }
}

#[derive(Debug, Copy, Clone, PartialEq, Eq)]
#[repr(i32)]
pub enum Status {
    Converged = 0,
    EvaluationLimit = 1,
    IterationLimit = 2,
    SearchLimit = 3,
    NoImprovement = 4,
    NonDescent = 5,
    InvalidStep = 6,
    NonFinite = 7,
}

#[derive(Debug)]
pub struct Fit {
    pub par: Vec<f64>,
    pub objective: f64,
    pub gradient: Vec<f64>,
    pub iterations: usize,
    pub evaluations: usize,
    pub status: Status,
}

/// Minimize an objective with its gradient. Validation errors precede the
/// first call. Inspect status even when the function returns Ok. On early
/// termination the result retains the best finite evaluation, including start.
pub fn minimize<F>(start: &[f64], control: Control, mut eval: F) -> Result<Fit, &'static str>
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
{
    let mut solver = Solver::new(start, control)?;
    let mut g = vec![0.0; start.len()];
    loop {
        g.fill(f64::NAN);
        let f = eval(&solver.x, &mut g);
        if let Some(status) = solver.advance(f, &g) {
            solver.best.status = status;
            return Ok(solver.best);
        }
    }
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

// ADMB reverse communication: after advance returns None, x is the next
// requested point. This also keeps every R callback outside the Rust stack.
struct Solver {
    ctl: Control,
    best: Fit,
    x: Vec<f64>,
    g: Vec<f64>,
    direction: Vec<f64>,
    h: Factor,
    history: [f64; 10],
    base_f: f64,
    base_slope: f64,
    local_f: f64,
    slope: f64,
    distance: f64,
    alpha: f64,
    trials: usize,
}

impl Solver {
    fn new(start: &[f64], ctl: Control) -> Result<Self, &'static str> {
        let n = start.len();
        if n == 0 || start.iter().any(|v| !v.is_finite()) {
            return Err("expected a nonempty, finite start");
        }
        if !ctl.crit.is_finite()
            || ctl.crit <= 0.0
            || !ctl.dfn.is_finite()
            || !ctl.min_improve.is_finite()
            || ctl.min_improve < 0.0
            || ctl.eval_max == 0
            || ctl.iter_max == 0
            || ctl.imax == 0
        {
            return Err("invalid optimizer controls");
        }
        Ok(Self {
            ctl,
            h: Factor::identity(n)?,
            best: Fit {
                par: start.to_vec(),
                gradient: vec![f64::NAN; n],
                objective: f64::NAN,
                iterations: 0,
                evaluations: 0,
                status: Status::NonFinite,
            },
            x: start.to_vec(),
            g: vec![0.0; n],
            direction: vec![0.0; n],
            history: [0.0; 10],
            base_f: 0.0,
            base_slope: 0.0,
            local_f: 0.0,
            slope: 0.0,
            distance: 0.0,
            alpha: 0.0,
            trials: 0,
        })
    }

    fn advance(&mut self, f: f64, g: &[f64]) -> Option<Status> {
        self.best.evaluations += 1;
        if !f.is_finite() || g.iter().any(|v| !v.is_finite()) {
            return Some(Status::NonFinite);
        }
        if self.best.evaluations == 1 || f <= self.best.objective {
            self.best.par.copy_from_slice(&self.x);
            self.best.gradient.copy_from_slice(g);
            self.best.objective = f;
        }
        if self.best.evaluations == 1 {
            let df = match self.ctl.dfn {
                0.0 => f,
                v if v < 0.0 => (v * f).abs(),
                v => v,
            };
            return self.direction_step(f, g, if df > 0.0 { df } else { 1.0 });
        }

        // newfmin.cpp, call2 and labels 40/50. The decrease test uses the
        // last extension point, the curvature test the initial slope.
        self.trials += 1;
        if self.trials > self.ctl.imax {
            return Some(Status::SearchLimit);
        }
        let next = dot(g, &self.direction);
        if !next.is_finite() {
            return Some(Status::InvalidStep);
        }
        let tolerance = if self.trials > 4 { 0.95 } else { 0.9 };
        if f <= self.local_f && (next / self.base_slope).abs() <= tolerance {
            let length = self.alpha + self.distance;
            self.h
                .update(&self.g, g, length, self.base_slope, next - self.base_slope);
            return self.direction_step(f, g, self.base_f - f);
        }
        if f > self.local_f || next > 0.0 {
            // Undo only the latest increment. Preserve ADMB's operation order.
            for (v, p) in self.x.iter_mut().zip(&self.direction) {
                *v -= self.alpha * p;
            }
            let z = 3.0 * (self.local_f - f) / self.alpha + next + self.slope;
            let root = (z * z - self.slope * next).max(0.0).sqrt();
            let scale = 1.0 - (next + root - z) / (2.0 * root + next - self.slope);
            self.alpha *= if f == 1e95 {
                0.001
            } else if scale > 10.0 {
                10.0
            } else {
                scale
            };
        } else {
            self.distance += self.alpha;
            self.alpha *= if self.slope < next {
                (next / (self.slope - next)).min(10.0)
            } else {
                10.0
            };
            self.local_f = f;
            self.slope = next;
        }
        self.trial()
    }

    fn direction_step(&mut self, f: f64, g: &[f64], df: f64) -> Option<Status> {
        if g.iter().all(|v| v.abs() <= self.ctl.crit) {
            // An earlier rejected trial can have a lower value but a worse
            // gradient. Success always describes the accepted stationary point.
            self.best.par.copy_from_slice(&self.x);
            self.best.gradient.copy_from_slice(g);
            self.best.objective = f;
            return Some(Status::Converged);
        }
        self.history.rotate_left(1);
        self.history[9] = f;
        if self.best.iterations > 15 && (self.history[0] - f).abs() < self.ctl.min_improve {
            return Some(Status::NoImprovement);
        }
        if self.best.evaluations >= self.ctl.eval_max {
            return Some(Status::EvaluationLimit);
        }
        if self.best.iterations >= self.ctl.iter_max {
            return Some(Status::IterationLimit);
        }
        self.best.iterations += 1;
        self.g.copy_from_slice(g);
        self.h.solve(g, &mut self.direction);
        self.slope = dot(&self.direction, g);
        if !self.slope.is_finite() || self.slope >= 0.0 {
            return Some(Status::NonDescent);
        }
        self.base_slope = self.slope;
        self.base_f = f;
        self.local_f = f;
        self.trials = 0;
        self.distance = 0.0;
        self.alpha = (-2.0 * df / self.slope).min(1.0);
        self.trial()
    }

    fn trial(&mut self) -> Option<Status> {
        if self.best.evaluations >= self.ctl.eval_max {
            return Some(Status::EvaluationLimit);
        }
        if !self.alpha.is_finite() || self.alpha <= 0.0 {
            return Some(Status::InvalidStep);
        }
        for (v, p) in self.x.iter_mut().zip(&self.direction) {
            *v += self.alpha * p;
            if !v.is_finite() {
                return Some(Status::InvalidStep);
            }
        }
        None
    }
}

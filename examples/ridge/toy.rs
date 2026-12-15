//! Four observations with x | u ~ N(u², theta²), u ~ N(0, 1).
//! The two modes (when present) have the same curvature. Evaluate one, as RTMB does.

fn evaluate(x: &[f64; 4], theta: f64, correct: bool) -> [f64; 2] {
    let n = x.len() as f64;
    let var = theta * theta;
    // From the stationary points of the joint density, q is the squared mode.
    let q = ((x.iter().sum::<f64>() - 0.5 * var) / n).max(0.0);
    let dq = if q > 0.0 { -theta / n } else { 0.0 };
    let (mut h, mut dh) = (1.0, 0.0); // unit prior curvature
    let mut sse = 0.0;
    for &obs in x {
        sse += (obs - q).powi(2);
        let term = (6.0 * q - 2.0 * obs) / var;
        if !correct || term > 0.0 {
            h += term;
            dh += 6.0 * dq / var - 2.0 * term / theta;
        }
    }
    // The prior's normalizing constant cancels the Laplace constant.
    // Only the determinant needs the derivative through the mode.
    let nll = 0.5 * (q + sse / var + n * (std::f64::consts::TAU * var).ln() + h.ln());
    let gradient = (n - sse / var) / theta + 0.5 * dh / h;
    [nll, gradient]
}

/// R .C interface. Pass four observations, one positive scale, the correction
/// flag and a two-double output buffer for the objective and derivative.
#[no_mangle]
pub unsafe extern "C" fn ridge_toy(
    x: *const [f64; 4],
    theta: *const f64,
    correct: *const i32,
    out: *mut [f64; 2],
) {
    unsafe {
        *out = evaluate(&*x, *theta, *correct != 0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transition_removes_only_the_ordinary_determinant() {
        let x = [0.5; 4];
        assert_eq!(evaluate(&x, 2.0, false)[0], f64::NEG_INFINITY);
        assert!(evaluate(&x, 2.0, true)[0].is_finite());
        assert_eq!(evaluate(&x, 1.0, true), evaluate(&x, 1.0, false));
    }
}

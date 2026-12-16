use admb_fmm::{minimize, Control, Status};

fn bowl(x: &[f64], g: &mut [f64]) -> f64 {
    for (a, b) in g.iter_mut().zip(x) {
        *a = 2.0 * b;
    }
    x.iter().map(|v| v * v).sum()
}

#[test]
fn malformed_inputs() {
    assert!(minimize(&[], Control::default(), bowl).is_err());
    assert!(minimize(&[f64::NAN], Control::default(), bowl).is_err());
    assert!(minimize(
        &[1.0],
        Control {
            crit: 0.0,
            ..Control::default()
        },
        bowl
    )
    .is_err());
    assert!(minimize(
        &[1.0],
        Control {
            eval_max: 0,
            ..Control::default()
        },
        bowl
    )
    .is_err());
}

#[test]
fn stationary_start() {
    let f = minimize(&[0., 0.], Control::default(), bowl).unwrap();
    assert_eq!(
        (f.status, f.evaluations, f.iterations),
        (Status::Converged, 1, 0)
    );
}

#[test]
fn stops_preserve_consistent_values() {
    for (ctl, status) in [
        (
            Control {
                eval_max: 1,
                ..Control::default()
            },
            Status::EvaluationLimit,
        ),
        (
            Control {
                iter_max: 1,
                ..Control::default()
            },
            Status::IterationLimit,
        ),
        (
            Control {
                imax: 1,
                ..Control::default()
            },
            Status::SearchLimit,
        ),
    ] {
        let f = minimize(&[4., -7.], ctl, bowl).unwrap();
        assert_eq!(f.status, status);
        let mut g = vec![0.; 2];
        assert_eq!(f.objective, bowl(&f.par, &mut g));
        assert_eq!(f.gradient, g);
        assert!(f.evaluations <= ctl.eval_max);
    }
}

#[test]
fn invalid_and_incomplete_callbacks() {
    let f = minimize(&[3.], Control::default(), |x, g| {
        if x[0] == 3. {
            bowl(x, g)
        } else {
            f64::INFINITY
        }
    })
    .unwrap();
    assert_eq!(f.status, Status::NonFinite);
    assert_eq!(f.par, vec![3.]);
    assert_eq!(f.objective, 9.);
    let broken = minimize(&[2., 3.], Control::default(), |_, g| {
        g[0] = 0.;
        0.
    })
    .unwrap();
    assert_eq!(broken.status, Status::NonFinite);
    assert!(broken.objective.is_nan());
}

#[test]
fn repeated_expansion_and_backtracking() {
    let f = minimize(&[-1.2, 1.], Control::default(), |x, g| {
        let a = 1. - x[0];
        let b = x[1] - x[0] * x[0];
        g[0] = -2. * a - 400. * x[0] * b;
        g[1] = 200. * b;
        a * a + 100. * b * b
    })
    .unwrap();
    assert_eq!(
        (f.status, f.iterations, f.evaluations),
        (Status::Converged, 36, 49)
    );
    assert!(f.objective < 1e-12);
    assert!(f.gradient.iter().all(|v| v.abs() < 1e-4));
}

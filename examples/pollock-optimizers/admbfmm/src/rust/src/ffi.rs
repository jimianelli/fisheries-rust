// Private ABI for bridge.c. R owns the input and output buffers and calls
// these routines synchronously. No R functions are invoked from Rust.
use super::{Control, Solver};
use std::{
    panic::{catch_unwind, AssertUnwindSafe},
    ptr, slice,
};

// SAFETY: start has n entries. Controls are checked by R and Solver::new.
// The returned handle belongs to exactly one R_ExecWithCleanup frame.
#[no_mangle]
unsafe extern "C" fn admbfmm_create(
    start: *const f64,
    n: usize,
    crit: f64,
    dfn: f64,
    improve: f64,
    evaluations: usize,
    iterations: usize,
    imax: usize,
) -> *mut Solver {
    let ctl = Control {
        crit,
        dfn,
        min_improve: improve,
        eval_max: evaluations,
        iter_max: iterations,
        imax,
    };
    catch_unwind(|| {
        Solver::new(slice::from_raw_parts(start, n), ctl)
            .map(|solver| Box::into_raw(Box::new(solver)))
            .unwrap_or(ptr::null_mut())
    })
    .unwrap_or(ptr::null_mut())
}

// SAFETY: solver is live and exclusively owned. g, point and grad have n
// entries. summary has three. The R bridge uses distinct output buffers.
#[no_mangle]
unsafe extern "C" fn admbfmm_step(
    handle: *mut Solver,
    f: f64,
    g: *const f64,
    point: *mut f64,
    grad: *mut f64,
    summary: *mut f64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        let s = &mut *handle;
        let n = s.x.len();
        match s.advance(f, slice::from_raw_parts(g, n)) {
            None => {
                ptr::copy_nonoverlapping(s.x.as_ptr(), point, n);
                -1
            }
            Some(status) => {
                let best = &s.best;
                ptr::copy_nonoverlapping(best.par.as_ptr(), point, n);
                ptr::copy_nonoverlapping(best.gradient.as_ptr(), grad, n);
                slice::from_raw_parts_mut(summary, 3).copy_from_slice(&[
                    best.objective,
                    best.iterations as f64,
                    best.evaluations as f64,
                ]);
                status as i32
            }
        }
    }))
    .unwrap_or(-2)
}

// SAFETY: the C cleanup runs once, including on R errors and interrupts.
#[no_mangle]
unsafe extern "C" fn admbfmm_destroy(handle: *mut Solver) {
    if !handle.is_null() {
        drop(Box::from_raw(handle));
    }
}

//! Cumulative burden kernel: a Rust library, a command-line program (main.rs) and one function that R
//! calls through `.C()` (the R + Rust arm, r/cb_hybrid_rust.R).

pub mod kernel;
pub mod rrandom;

use kernel::Estimator;

/// For R's `.C()`: every argument is a pointer to memory that R owns.
///
/// In:  n rows (group numbered from 1 in order of first appearance, time, cause, tstart); nboot and the
///      weights R drew (nsub numbers per replicate, replicate after replicate); estimator 0 = base case,
///      1 = Aalen-Johansen; max_grid, the room in grid and point (reps has max_grid * nboot).
/// Out: ngrid; near, the pairs of distinct times closer than aeqSurv's tolerance; grid and point (ngrid
///      numbers each); reps (ngrid numbers per replicate, replicate after replicate; a failed replicate is
///      all NaN); status 0 = done, 1 = an entry time is not before the exit time, 2 = other invalid input or
///      a result that is not finite, 3 = not enough room.
///
/// # Safety
/// The pointers must be valid for the lengths given above, as they are when R makes the call.
#[no_mangle]
pub unsafe extern "C" fn cb_bootstrap_r(
    n: *const i32,
    group: *const i32,
    time: *const f64,
    cause: *const i32,
    tstart: *const f64,
    nsub: *const i32,
    nboot: *const i32,
    weights: *const f64,
    estimator: *const i32,
    max_grid: *const i32,
    ngrid: *mut i32,
    near: *mut i32,
    grid: *mut f64,
    point: *mut f64,
    reps: *mut f64,
    status: *mut i32,
) {
    let result = std::panic::catch_unwind(|| {
        let (n, nsub, nboot, room) = (*n as usize, *nsub as usize, *nboot as usize, *max_grid as usize);
        let group: Vec<usize> = std::slice::from_raw_parts(group, n).iter().map(|&g| (g - 1) as usize).collect();
        let cause: Vec<u8> = std::slice::from_raw_parts(cause, n).iter().map(|&c| c.clamp(0, 3) as u8).collect();
        let est = if *estimator == 0 { Estimator::Baseline } else { Estimator::Aj };
        let p = match kernel::prepare(
            &group,
            std::slice::from_raw_parts(time, n),
            &cause,
            std::slice::from_raw_parts(tstart, n),
            est,
        ) {
            Ok(p) => p,
            Err(e) => return if e.starts_with("Tstop") { 1 } else { 2 },
        };
        let g = p.grid.len();
        if g > room || p.nsub != nsub {
            return 3;
        }
        *ngrid = g as i32;
        std::slice::from_raw_parts_mut(grid, g).copy_from_slice(&p.grid);
        match kernel::point(&p, est) {
            Ok(v) => std::slice::from_raw_parts_mut(point, g).copy_from_slice(&v),
            Err(_) => return 2,
        }
        *near = p.near_ties as i32;
        if nboot > 0 {
            let w = std::slice::from_raw_parts(weights, nsub * nboot);
            kernel::replicates(&p, est, nboot, 0, Some(w), 1, std::slice::from_raw_parts_mut(reps, g * nboot));
        }
        0
    });
    *status = result.unwrap_or(2);
}

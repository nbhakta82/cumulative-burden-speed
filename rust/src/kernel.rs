//! Cumulative burden by the direct formula. The method and the two estimators are described in
//! python/cbkernel/core.py; this file does the same arithmetic in the same order.

use crate::rrandom::RSampler;

/// exp(-13) as R gives it: added when an event falls at the entry time.
pub const TIE_SHIFT: f64 = 2.2603294069810542e-06;
/// The base case returns one row (time 20, burden 0) when there is no event.
pub const NO_EVENT_TIME: f64 = 20.0;
/// sqrt(.Machine$double.eps), survival::aeqSurv's default tolerance for treating times as equal.
pub const TIME_TOLERANCE: f64 = 1.4901161193847656e-8;
/// Added to the cutoff for the shifts of 2e-13 to 4e-13 that crprep makes.
pub const NEAR_MARGIN: f64 = 1e-9;
/// The base case's tolerance for a weighted hazard outside 0 to 1.
pub const HAZARD_TOL: f64 = 1e-10;
/// crprep's tie-breaking shift.
pub const PREC: f64 = 1000.0 * f64::EPSILON;
/// G(t-) H(t-) below this at a competing event: refuse, its reciprocal would overflow.
pub const MIN_WEIGHT: f64 = 1e-100;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Estimator {
    /// Reproduces MCCfunctions_Revised.R.
    Baseline,
    /// Aalen-Johansen with delayed entry.
    Aj,
}

/// One event order: one record per subject, and where its times fall on the order's own time axis.
pub struct Order {
    nt: usize,
    ia: Vec<u32>,
    ix: Vec<u32>,
    status: Vec<u8>,
    /// subjects whose entry time in this order is not zero
    del: Vec<bool>,
    ev_idx: Vec<u32>,
    ev_time: Vec<f64>,
    ev_pos: Vec<u32>,
}

pub struct Prepared {
    pub nsub: usize,
    pub grid: Vec<f64>,
    /// Pairs of distinct times closer than aeqSurv's tolerance (delayed entry only). The R base case treats
    /// them as equal and this code does not, so the results can differ from it.
    pub near_ties: usize,
    delayed: Vec<bool>,
    truncated: bool,
    orders: Vec<Order>,
    max_nt: usize,
}

pub struct Scratch {
    wa: Vec<f64>,
    w0: Vec<f64>,
    w1: Vec<f64>,
    w2: Vec<f64>,
    risk: Vec<f64>,
    hm: Vec<f64>,
    total: Vec<f64>,
    /// set when the base case's crprep would fail: an order with events has no subject with a non-zero entry
    failed: bool,
}

impl Scratch {
    pub fn new(p: &Prepared) -> Self {
        let m = p.max_nt.max(1);
        Scratch {
            wa: vec![0.0; m],
            w0: vec![0.0; m],
            w1: vec![0.0; m],
            w2: vec![0.0; m],
            risk: vec![0.0; m],
            hm: vec![0.0; m],
            total: vec![0.0; p.grid.len() + 1],
            failed: false,
        }
    }
}

/// group: the subject of each row, numbered from 0 in order of first appearance.
pub fn prepare(
    group: &[usize],
    time: &[f64],
    cause: &[u8],
    tstart: &[f64],
    est: Estimator,
) -> Result<Prepared, String> {
    let n = group.len();
    if n >= u32::MAX as usize / 2 {
        return Err("more than 2^31 rows is not supported".into());
    }
    if time.len() != n || cause.len() != n || tstart.len() != n {
        return Err("id, time, cause and Tstart must have the same length".into());
    }
    if time.iter().chain(tstart).any(|v| !v.is_finite()) {
        return Err("missing or infinite times".into());
    }
    if time.iter().chain(tstart).any(|&v| v < 0.0) {
        return Err("negative times are not supported".into());
    }
    if cause.iter().any(|&c| c > 2) {
        return Err("cause must be 0, 1 or 2".into());
    }
    let nsub = group.iter().max().map_or(0, |m| m + 1);
    let time: Vec<f64> = (0..n)
        .map(|i| if time[i] == tstart[i] { tstart[i] + TIE_SHIFT } else { time[i] })
        .collect();
    // tied times within a subject: event, censoring, competing event
    let key = |c: u8| match c {
        1 => 0u8,
        0 => 1,
        _ => 2,
    };
    let mut rows: Vec<usize> = (0..n).collect();
    rows.sort_by(|&i, &j| {
        group[i]
            .cmp(&group[j])
            .then(time[i].partial_cmp(&time[j]).unwrap())
            .then(key(cause[i]).cmp(&key(cause[j])))
    });
    let mut counts = vec![0usize; nsub];
    let mut delayed = vec![false; nsub];
    for i in 0..n {
        counts[group[i]] += 1;
        if tstart[i] != 0.0 {
            delayed[group[i]] = true;
        }
    }
    if counts.iter().any(|&c| c == 0) {
        return Err("subject numbers must run from 0 to n-1 without gaps".into());
    }
    let truncated = delayed.iter().any(|&d| d);
    let mut first = vec![0usize; nsub];
    for s in 1..nsub {
        first[s] = first[s - 1] + counts[s - 1];
    }
    let mut n_orders = 0;
    for s in 0..nsub {
        for k in 0..counts[s] {
            if cause[rows[first[s] + k]] == 1 {
                n_orders = n_orders.max(k + 1);
            }
        }
    }

    let mut p = Prepared { nsub, grid: Vec::new(), near_ties: 0, delayed, truncated, orders: Vec::new(), max_nt: 0 };
    for k in 1..=n_orders {
        let mut a = Vec::with_capacity(nsub);
        let mut x = Vec::with_capacity(nsub);
        let mut status = Vec::with_capacity(nsub);
        for s in 0..nsub {
            let r = rows[first[s] + counts[s].min(k) - 1]; // the kth record, or the last one
            let mut st = cause[r];
            if counts[s] < k && st == 1 {
                st = 0; // a last record that is an event: censored there
            }
            a.push(tstart[r]);
            x.push(time[r]);
            status.push(st);
        }
        if !status.iter().any(|&s| s == 1) {
            continue;
        }
        if truncated && (0..nsub).any(|s| a[s] >= x[s]) {
            return Err("Tstop must be greater than Tstart".into());
        }
        let mut times: Vec<f64> = x.iter().chain(a.iter()).copied().collect();
        times.sort_by(|u, v| u.partial_cmp(v).unwrap());
        times.dedup();
        let at = |v: f64| times.partition_point(|&t| t < v) as u32;
        let ix: Vec<u32> = x.iter().map(|&v| at(v)).collect();
        let ia: Vec<u32> = a.iter().map(|&v| at(v)).collect();
        let mut ev_idx: Vec<u32> = (0..nsub).filter(|&s| status[s] == 1).map(|s| ix[s]).collect();
        ev_idx.sort_unstable();
        ev_idx.dedup();
        let ev_time = ev_idx.iter().map(|&u| times[u as usize]).collect();
        p.max_nt = p.max_nt.max(times.len());
        if truncated && p.orders.is_empty() {
            // ages so large that crprep's tie-breaking shift is lost in floating point
            if x.iter().any(|&v| v + PREC == v) || a.iter().any(|&v| v + 2.0 * PREC == v) {
                p.near_ties += 1;
            }
        }
        if truncated {
            // the largest tolerance aeqSurv could use in any resample: its mean is at most the largest time
            let largest = times.iter().fold(0.0f64, |m, t| m.max(t.abs()));
            let tol = TIME_TOLERANCE * largest.max(1.0) + NEAR_MARGIN;
            p.near_ties += times.windows(2).filter(|w| w[1] - w[0] <= tol).count();
        }
        let del: Vec<bool> = a.iter().map(|&v| v != 0.0).collect();
        p.orders.push(Order { nt: times.len(), ia, ix, status, del, ev_idx, ev_time, ev_pos: Vec::new() });
    }

    // The time points of the full-data curve: event times where the order's cumulative incidence rises.
    let ones = vec![1.0; nsub];
    let mut s = Scratch::new(&p);
    let mut grid: Vec<f64> = Vec::new();
    for k in 0..p.orders.len() {
        let m = p.orders[k].ev_idx.len();
        p.orders[k].ev_pos = (0..m as u32).collect();
        s.total = vec![0.0; m + 1];
        s.failed = false;
        order_increments(&p.orders[k], &ones, est, truncated, &mut s);
        if s.failed {
            return Err("the base case's weighted estimator fails here: an order with events has no subject with a non-zero entry time, or a weighted hazard is outside 0 to 1".into());
        }
        grid.extend((0..m).filter(|&j| s.total[j] != 0.0).map(|j| p.orders[k].ev_time[j]));
    }
    if p.orders.is_empty() {
        grid.push(NO_EVENT_TIME);
    } else if !truncated {
        grid.push(0.0);
    }
    grid.sort_by(|u, v| u.partial_cmp(v).unwrap());
    grid.dedup();
    if grid.is_empty() {
        return Err("no estimable event times: the risk set is empty or the weights are not defined".into());
    }
    for od in p.orders.iter_mut() {
        od.ev_pos = od.ev_time.iter().map(|&t| grid.partition_point(|&g| g < t) as u32).collect();
    }
    p.grid = grid;
    Ok(p)
}

/// Adds to s.total, at the order's positions, the rise of its cumulative incidence for subject weights w.
fn order_increments(od: &Order, w: &[f64], est: Estimator, truncated: bool, s: &mut Scratch) {
    let m = od.nt;
    s.wa[..m].fill(0.0);
    s.w0[..m].fill(0.0);
    s.w1[..m].fill(0.0);
    s.w2[..m].fill(0.0);
    for i in 0..w.len() {
        let wi = w[i];
        if wi != 0.0 {
            s.wa[od.ia[i] as usize] += wi;
            let j = od.ix[i] as usize;
            match od.status[i] {
                0 => s.w0[j] += wi,
                1 => s.w1[j] += wi,
                _ => s.w2[j] += wi,
            }
        }
    }
    let mut e = 0;
    let n_ev = od.ev_idx.len();
    let (mut ca, mut cx) = (0.0f64, 0.0f64);
    if est == Estimator::Baseline && truncated {
        let (mut evw, mut dw) = (0.0f64, 0.0f64);
        for i in 0..w.len() {
            if w[i] != 0.0 {
                if od.status[i] == 1 {
                    evw += w[i];
                }
                if od.del[i] {
                    dw += w[i];
                }
            }
        }
        if evw > 0.0 && dw == 0.0 {
            s.failed = true;
            return;
        }
    }
    if est == Estimator::Aj || !truncated {
        let mut surv = 1.0f64;
        for u in 0..m {
            let n = ca - cx;
            if e < n_ev && od.ev_idx[e] as usize == u {
                if s.w1[u] > 0.0 {
                    s.total[od.ev_pos[e] as usize] += surv * (s.w1[u] / n);
                }
                e += 1;
            }
            if n > 0.0 {
                surv *= 1.0 - (s.w1[u] + s.w2[u]) / n;
            }
            ca += s.wa[u];
            cx += s.w0[u] + s.w1[u] + s.w2[u];
        }
        return;
    }
    for u in 0..m {
        s.risk[u] = ca - cx;
        ca += s.wa[u];
        cx += s.w0[u] + s.w1[u] + s.w2[u];
        s.hm[u] = if s.wa[u] > 0.0 { 1.0 - s.wa[u] / (ca - cx) } else { 1.0 };
    }
    let mut acc = 1.0f64;
    for u in (0..m).rev() {
        acc *= s.hm[u];
        s.hm[u] = acc;
    }
    let (mut g, mut c, mut surv, mut before) = (1.0f64, 0.0f64, 1.0f64, 0.0f64);
    for u in 0..m {
        let weight = g * s.hm[u];
        if e < n_ev && od.ev_idx[e] as usize == u {
            if s.w1[u] > 0.0 {
                let h = s.w1[u] / (s.risk[u] + weight * c);
                if !(h >= -HAZARD_TOL && h <= 1.0 + HAZARD_TOL) {
                    s.failed = true; // also catches NaN
                    return;
                }
                surv *= 1.0 - h.clamp(0.0, 1.0);
            }
            let cif = 1.0 - surv;
            s.total[od.ev_pos[e] as usize] += cif - before;
            before = cif;
            e += 1;
        }
        if s.w0[u] > 0.0 {
            g *= 1.0 - s.w0[u] / s.risk[u];
        }
        if s.w2[u] > 0.0 {
            c += if weight > MIN_WEIGHT { s.w2[u] / weight } else { f64::NAN };
        }
    }
}

/// Cumulative burden on p.grid for subject weights w.
pub fn curve(p: &Prepared, w: &[f64], est: Estimator, s: &mut Scratch, out: &mut [f64]) {
    let truncated = p.truncated && (0..p.nsub).any(|i| p.delayed[i] && w[i] != 0.0);
    s.total.fill(0.0);
    s.failed = false;
    for od in &p.orders {
        order_increments(od, w, est, truncated, s);
    }
    if s.failed {
        out.fill(f64::NAN);
        return;
    }
    let mut acc = 0.0;
    for j in 0..p.grid.len() {
        acc += s.total[j];
        out[j] = acc;
    }
}

pub fn point(p: &Prepared, est: Estimator) -> Result<Vec<f64>, String> {
    let mut out = vec![0.0; p.grid.len()];
    curve(p, &vec![1.0; p.nsub], est, &mut Scratch::new(p), &mut out);
    if out.iter().any(|v| !v.is_finite()) {
        return Err("the cumulative burden is not finite (empty risk set or undefined weights)".into());
    }
    Ok(out)
}

/// Replicate curves, one after another (replicate b at b * grid length).
/// weights: None to draw the subjects as R does (set.seed(b + seed_offset); sample(uid, replace = TRUE)),
/// or the number of times each subject is drawn, replicate after replicate.
pub fn replicates(
    p: &Prepared,
    est: Estimator,
    nboot: usize,
    seed_offset: u32,
    weights: Option<&[f64]>,
    threads: usize,
    out: &mut [f64],
) {
    let g = p.grid.len();
    let work = |first: usize, chunk: &mut [f64]| {
        let mut s = Scratch::new(p);
        let mut sampler = RSampler::new();
        let mut w = vec![0.0; p.nsub];
        for (j, row) in chunk.chunks_mut(g).enumerate() {
            let b = first + j;
            match weights {
                Some(all) => curve(p, &all[b * p.nsub..(b + 1) * p.nsub], est, &mut s, row),
                None => {
                    sampler.counts((b as u32 + 1).wrapping_add(seed_offset), &mut w);
                    curve(p, &w, est, &mut s, row);
                }
            }
            if row.iter().any(|v| !v.is_finite()) {
                row.fill(f64::NAN); // a failed replicate fails as a whole
            }
        }
    };
    let threads = threads.clamp(1, nboot.max(1));
    if threads == 1 {
        work(0, out);
        return;
    }
    let per = nboot.div_ceil(threads);
    std::thread::scope(|scope| {
        for (t, chunk) in out.chunks_mut(per * g).enumerate() {
            let work = &work;
            scope.spawn(move || work(t * per, chunk));
        }
    });
}

/// The ceiling(0.025 n)th and ceiling(0.975 n)th smallest of the valid replicates at each time point.
pub fn interval(reps: &[f64], g: usize) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let valid: Vec<&[f64]> = reps.chunks(g).filter(|r| r.iter().all(|v| v.is_finite())).collect();
    let nv = valid.len();
    if nv < 2 {
        return Err("Fewer than 2 successful bootstrap replicates".into());
    }
    let lo = ((0.025 * nv as f64).ceil() as usize).max(1) - 1;
    let hi = ((0.975 * nv as f64).ceil() as usize).max(1) - 1;
    let (mut low, mut up) = (vec![0.0; g], vec![0.0; g]);
    let mut col = vec![0.0; nv];
    for j in 0..g {
        for (b, r) in valid.iter().enumerate() {
            col[b] = r[j];
        }
        let cmp = |u: &f64, v: &f64| u.partial_cmp(v).unwrap();
        low[j] = *col.select_nth_unstable_by(lo, cmp).1;
        up[j] = *col.select_nth_unstable_by(hi, cmp).1;
    }
    Ok((low, up, nv))
}

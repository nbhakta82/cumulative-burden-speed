"""The bootstrap loop of core.py, compiled with Numba. Same arithmetic in the same order, one subject at a time."""
import numpy as np
from numba import njit


@njit(cache=True)
def _replicates(weights, nt, ia, ix, status, dl, ev_ptr, ev_idx, ev_pos, delayed, truncated, baseline, ngrid):
    nboot, nsub = weights.shape
    n_orders = len(nt)
    m_max = 1
    for k in range(n_orders):
        m_max = max(m_max, nt[k])
    wa = np.empty(m_max)
    w0 = np.empty(m_max)
    w1 = np.empty(m_max)
    w2 = np.empty(m_max)
    risk = np.empty(m_max)
    hm = np.empty(m_max)
    total = np.empty(ngrid + 1)
    out = np.empty((nboot, ngrid))
    for b in range(nboot):
        w = weights[b]
        weighted = False
        if truncated and baseline:
            for i in range(nsub):
                if delayed[i] and w[i] != 0.0:
                    weighted = True
                    break
        total[:] = 0.0
        failed = False
        for k in range(n_orders):
            m = nt[k]
            if weighted:
                # the base case's crprep fails if an order with events has no subject with a non-zero entry
                evw = 0.0
                dw = 0.0
                for i in range(nsub):
                    if w[i] != 0.0:
                        if status[k, i] == 1:
                            evw += w[i]
                        if dl[k, i]:
                            dw += w[i]
                if evw > 0.0 and dw == 0.0:
                    failed = True
                    break
            wa[:m] = 0.0
            w0[:m] = 0.0
            w1[:m] = 0.0
            w2[:m] = 0.0
            for i in range(nsub):
                wi = w[i]
                if wi != 0.0:
                    wa[ia[k, i]] += wi
                    s = status[k, i]
                    if s == 0:
                        w0[ix[k, i]] += wi
                    elif s == 1:
                        w1[ix[k, i]] += wi
                    else:
                        w2[ix[k, i]] += wi
            e = ev_ptr[k]
            e_end = ev_ptr[k + 1]
            ca = 0.0
            cx = 0.0
            if not weighted:
                surv = 1.0
                for u in range(m):
                    n = ca - cx
                    if e < e_end and ev_idx[e] == u:
                        if w1[u] > 0.0:
                            total[ev_pos[e]] += surv * (w1[u] / n)
                        e += 1
                    if n > 0.0:
                        surv *= 1.0 - (w1[u] + w2[u]) / n
                    ca += wa[u]
                    cx += w0[u] + w1[u] + w2[u]
                continue
            for u in range(m):
                risk[u] = ca - cx
                ca += wa[u]
                cx += w0[u] + w1[u] + w2[u]
                hm[u] = 1.0 - wa[u] / (ca - cx) if wa[u] > 0.0 else 1.0
            acc = 1.0
            for u in range(m - 1, -1, -1):
                acc *= hm[u]
                hm[u] = acc
            g = 1.0
            c = 0.0
            surv = 1.0
            before = 0.0
            for u in range(m):
                weight = g * hm[u]
                if e < e_end and ev_idx[e] == u:
                    if w1[u] > 0.0:
                        h = w1[u] / (risk[u] + weight * c)
                        if not (h >= -1e-10 and h <= 1.0 + 1e-10):          # also catches NaN
                            failed = True
                            break
                        surv *= 1.0 - min(1.0, max(0.0, h))
                    cif = 1.0 - surv
                    total[ev_pos[e]] += cif - before
                    before = cif
                    e += 1
                if w0[u] > 0.0:
                    g *= 1.0 - w0[u] / risk[u]
                if w2[u] > 0.0:
                    c += w2[u] / weight if weight > 1e-100 else np.nan
            if failed:
                break
        if failed:
            out[b, :] = np.nan
            continue
        acc = 0.0
        for j in range(ngrid):
            acc += total[j]
            out[b, j] = acc
    return out


def pack(p):
    """The prepared orders as flat arrays."""
    k = len(p.orders)
    nt = np.array([len(od.times) for od in p.orders], dtype=np.int64)
    ia = np.array([od.ia for od in p.orders], dtype=np.int32).reshape(k, p.nsub)
    ix = np.array([od.ix for od in p.orders], dtype=np.int32).reshape(k, p.nsub)
    status = np.array([od.status for od in p.orders], dtype=np.int8).reshape(k, p.nsub)
    if p.nsub >= 2**31 or int(nt.max(initial=0)) >= 2**31:
        raise ValueError("more than 2^31 subjects or time points is not supported by the Numba kernel")
    dl = np.array([od.dsub_mask for od in p.orders], dtype=np.int8).reshape(k, p.nsub)
    ev_ptr = np.zeros(k + 1, dtype=np.int64)
    ev_ptr[1:] = np.cumsum([len(od.events) for od in p.orders])
    ev_idx = np.concatenate([od.events for od in p.orders] + [np.zeros(0, dtype=np.int64)]).astype(np.int64)
    ev_pos = np.concatenate([od.pos for od in p.orders] + [np.zeros(0, dtype=np.int64)]).astype(np.int64)
    return nt, ia, ix, status, dl, ev_ptr, ev_idx, ev_pos, p.delayed, p.truncated


def kernel(p, weights, estimator):
    return _replicates(np.ascontiguousarray(weights, dtype=np.float64), *pack(p), estimator == "baseline", len(p.grid))

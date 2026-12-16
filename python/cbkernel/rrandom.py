"""R's subject resampling, reproduced: set.seed(seed); sample(uid, replace = TRUE).

Covers R 3.6 and later with the default generator (Mersenne-Twister) and the default sample kind
("Rejection"). The approach follows tools/r_random.py in the SHEENA kit; this version also handles more
than 32,768 subjects (R then draws two or more 16-bit pieces per try).
"""
import threading

import numpy as np


def _lcg_table():
    """R fills the generator's 624 numbers with s -> 69069 s + 1 (mod 2^32), after 51 warm-up steps.
    Step j from a start s is A[j] * s + C[j], so the whole table is one multiplication."""
    a, c, mult, add = 1, 0, [], []
    for j in range(675):
        a, c = (69069 * a) & 0xFFFFFFFF, (69069 * c + 1) & 0xFFFFFFFF
        if j >= 51:
            mult.append(a), add.append(c)
    return np.array(mult, dtype=np.uint64), np.array(add, dtype=np.uint64)


_MULT, _ADD = _lcg_table()


class _PerThread(threading.local):
    def __init__(self):
        self.generator = np.random.MT19937(0)


_local = _PerThread()


def _mt_state(seed):
    s = np.uint64(int(seed) & 0xFFFFFFFF)
    return ((_MULT * s + _ADD) & np.uint64(0xFFFFFFFF)).astype(np.uint32)


def r_sample_indices(seed, n):
    """Positions (0-based) that R's sample.int(n, n, replace = TRUE) returns after set.seed(seed)."""
    n = int(n)
    bg = _local.generator                                 # one generator per thread: its state is replaced at every call
    bg.state = {"bit_generator": "MT19937", "state": {"key": _mt_state(seed), "pos": 624}}
    bits = (n - 1).bit_length()                           # ceiling(log2(n)), as R
    pieces = bits // 16 + 1
    mask = np.uint64((1 << bits) - 1)
    out = np.empty(n, dtype=np.int64)
    filled = 0
    while filled < n:
        tries = int((n - filled) * (1 << bits) / n * 1.1) + 64
        raw = (bg.random_raw(tries * pieces) >> np.uint64(16)).reshape(tries, pieces)
        v = np.zeros(tries, dtype=np.uint64)
        for j in range(pieces):
            v = v * np.uint64(65536) + raw[:, j]
        v &= mask
        ok = v[v < np.uint64(n)][: n - filled]
        out[filled: filled + len(ok)] = ok
        filled += len(ok)
    return out

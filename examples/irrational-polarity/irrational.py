"""Reproducible prime phase experiments. Run with Python 3.11+, NumPy and mpmath.

The target score is D_a(n) = 2 * distance(n*a, integers). PI is twice the AUC
minus one with a half point for ties. No fitted parameters or random labels.
"""

import csv
import math
from pathlib import Path

import numpy as np
from mpmath import mp

mp.dps = 85
OUT = Path(__file__).resolve().parent
EPS = mp.sqrt(2) / 10**10
CONTROLS = (6, 2, 4, 11, 3)
ALPHAS = [(f"1/{q}+eps", 1 / mp.mpf(q) + EPS, q) for q in CONTROLS] + [
    ("sqrt(2)", mp.sqrt(2), 0),
    ("phi", +mp.phi, 0),
    ("pi", +mp.pi, 0),
    ("e", +mp.e, 0),
    ("ln(2)", mp.log(2), 0),
    ("K (unclassified)", +mp.khinchin, 0),
]
HARM = (1, 2, 3, 4, 6, 11)


def label_primes(a, b):
    """Segmented Eratosthenes sieve, including both endpoints."""
    assert 2 <= a < b
    upto = math.isqrt(b)
    small = np.ones(upto + 1, bool)
    small[:2] = False
    for p in range(2, math.isqrt(upto) + 1):
        if small[p]:
            small[p * p :: p] = False
    labels = np.ones(b - a + 1, bool)
    for d in np.flatnonzero(small):
        p = int(d)
        labels[max(p * p, ((a + p - 1) // p) * p) - a :: p] = False
    # Direct trial division on deterministic spots.
    for k in [0, 5, 7, len(labels) // 2, len(labels) - 1, *np.flatnonzero(labels)[:3]]:
        n = a + int(k)
        assert bool(labels[k]) == all(n % j for j in range(2, math.isqrt(n) + 1))
    return labels


def fold(a, n):
    """Reduce a 96-bit coefficient modulo 1 before any floating-point conversion."""
    assert 0 <= n[0] and n[-1] < 2**37
    tick = 1 << 24
    c = int(mp.nint(mp.frac(a) * (tick**4)))
    phase = np.zeros(len(n))
    carry = 0
    for j in range(4):
        block = ((c >> (24 * j)) & (tick - 1)) * n + carry
        phase += (block & (tick - 1)) / float(tick ** (4 - j))
        carry = block >> 24
    d = 2 * np.minimum(phase, 1 - phase)
    for k in [0, 1, 137, len(n) // 2, -1]:
        u = mp.frac(a * int(n[k]))
        assert abs(d[k] - float(2 * min(u, 1 - u))) < 5e-16
    return d


def polarity(d, y):
    """Tie-aware PI by cumulative wins in sorted score order."""
    ix = np.argsort(d, kind="stable")
    score = d[ix]
    mid = np.arange(1, len(y) + 1, dtype=float)
    ds = np.diff(score)
    if np.any(ds == 0):
        cuts = np.flatnonzero(np.r_[True, ds != 0, True])
        mid = np.repeat((cuts[:-1] + cuts[1:] + 1) / 2, np.diff(cuts))
    else:
        # A stronger check than testing for equal floating values.
        assert ds.min() > 1e-15
    pos = int(y.sum())
    neg = len(y) - pos
    assert pos and neg
    return float((2 * mid[y[ix]].sum() - pos * (len(y) + 1)) / (pos * neg))


def matched(d, n, y, q, blocks=1):
    """Mean of within-residue PIs, giving each common class equal weight."""
    assert len(n) % blocks == 0
    r = n % q + q * ((n - n[0]) // (len(n) // blocks))
    ix = np.lexsort((d, r))
    g = r[ix]
    assert np.all((np.diff(d[ix]) > 1e-15) | (np.diff(g) != 0))
    pos = np.bincount(r[y], minlength=q * blocks)
    counts = np.bincount(r, minlength=q * blocks)
    neg = counts - pos
    shared = (pos > 0) & (neg > 0)
    starts = counts.cumsum() - counts
    ranks = np.arange(1, len(n) + 1) - starts[g]
    z = y[ix]
    sums = np.bincount(g[z], weights=ranks[z], minlength=q * blocks)
    assert shared.sum() == blocks * sum(math.gcd(k, q) == 1 for k in range(q))
    v = (2 * sums - (counts + 1) * pos)[shared] / (pos * neg)[shared]
    return float(v.mean()), len(v)


def means(d, y):
    return [float(np.cos((math.pi * h) * d[y]).mean()) for h in HARM]


def baseline(q):
    """Exact rational-centre comparison on one residue period using independent draws."""
    d = [min(r, q - r) for r in range(q)]
    return np.mean(
        [int(d[r] > v) - int(d[r] < v) for r in range(q) if math.gcd(r, q) == 1 for v in d]
    )


def write(name, cols, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(cols)
        writer.writerows(rows)


def main():
    a, b = 100000, 1099999
    n = np.arange(a, b + 1, dtype=np.int64)
    prime = label_primes(a, b)
    wheel = np.gcd(n, 210) == 1
    assert prime.sum() == 76122 and wheel.sum() == 228572 and np.all(wheel[prime])
    # A tiny brute-force comparison includes ties in both classes.
    z = np.array([2, 3, 2, 4, 1, 4, 4])
    y = np.array([0, 1, 1, 0, 0, 1, 0], bool)
    assert abs(polarity(z, y) - np.sign(z[y, None] - z[~y]).mean()) < 1e-14
    rows = []
    for name, coef, q in ALPHAS:
        d = fold(coef, n)
        raw = polarity(d, prime)
        filtered = polarity(d[wheel], prime[wheel])
        h = means(d, prime)
        if q:
            # The manufactured phase stays within the predicted rational band.
            base = 2 * np.minimum(n % q, (-n) % q) / q
            assert np.max(np.abs(np.abs(d - base) - 2 * float(EPS) * n)) < 1e-14
            assert 2 * float(EPS) * int(n[-1]) < 1 / q
            assert abs(h[HARM.index(q)] - 1) < 0.0001
            mm, k = matched(d, n, prime, q)
            rat = baseline(q)
            rational_obs = polarity(base, prime)
            if q == 2:
                assert abs(filtered - polarity(-n[wheel], prime[wheel])) < 1e-15
        else:
            mm, k, rat, rational_obs = "", "", "", ""
        m210, k210 = matched(d, n, prime, 210)
        m2310, k2310 = matched(d, n, prime, 2310)
        mtime, kt = matched(d, n, prime, 2310, 10)
        assert (k210, k2310, kt) == (48, 480, 4800)
        vals = [
            name,
            raw,
            filtered,
            mm,
            k,
            m210,
            m2310,
            rat,
            *h,
            mp.nstr(coef, 53),
            mtime,
            rational_obs,
        ]
        rows.append(vals)
        print(name, *(round(v, 7) if isinstance(v, float) else v for v in vals[1:9]), flush=True)
    write(
        "irrational_summary.csv",
        [
            "alpha",
            "PI_all",
            "PI_coprime210",
            "PI_match_q",
            "common_classes_q",
            "PI_match210",
            "PI_match2310",
            "rational_centre_PI",
            *[f"C{h}" for h in HARM],
            "alpha_value",
            "PI_match2310_10blocks",
            "rational_centre_PI_observed",
        ],
        rows,
    )
    intervals = [(a, b), (1100000, 2099999)]
    for u in [1, 2, 3, 4, 5, 6, 8, 10, 11, 12]:
        center = int(mp.nint(mp.mpf(u) / (12 * EPS)))
        intervals.append((center - 100000, center + 99999))
    assert all(intervals[i][1] < intervals[i + 1][0] for i in range(len(intervals) - 1))
    rows = []
    for lo, hi in intervals:
        n = np.arange(lo, hi + 1, dtype=np.int64)
        prime = label_primes(lo, hi)
        wheel = np.gcd(n, 210) == 1
        for name, coef, q in ALPHAS[: len(CONTROLS)]:
            d = fold(coef, n)
            rows.append(
                [
                    lo,
                    hi,
                    int(prime.sum()),
                    float((lo + hi) * EPS / 2),
                    name,
                    polarity(d, prime),
                    polarity(d[wheel], prime[wheel]),
                    *means(d, prime),
                ]
            )
    write(
        "irrational_windows.csv",
        [
            "lo",
            "hi",
            "prime_count",
            "midpoint_drift",
            "alpha",
            "PI_all",
            "PI_coprime210",
            *[f"C{h}" for h in HARM],
        ],
        rows,
    )
    print("All checks passed.", flush=True)


if __name__ == "__main__":
    main()

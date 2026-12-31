"""Independent ordering certificate for the main irrational over all test windows.

A dyadic lower bound for sqrt(2) gives rational approximations to every folded
score. The distance to the nearest integer is 1-Lipschitz. In the units below
the distance errors are <= 6 n. A minimum adjacent difference > 12 max(n)
certifies all comparisons, including those used by the filtered sample.
"""

import csv
import json
import math
from pathlib import Path

here = Path(__file__).resolve().parent


def primes_upto(n):
    ok = bytearray([1]) * (n + 1)
    ok[:2] = b"\0\0"
    for p in range(2, math.isqrt(n) + 1):
        if ok[p]:
            ok[p * p :: p] = b"\0" * len(range(p * p, n + 1, p))
    return [p for p, x in enumerate(ok) if x]


def check(row):
    l, h = int(row["lo"]), int(row["hi"])
    primes = bytearray([1]) * (h - l + 1)
    for p in primes_upto(math.isqrt(h)):
        start = max(p * p, -(-l // p) * p) - l
        primes[start::p] = b"\0" * len(range(start, h - l + 1, p))
    assert sum(primes) == int(row["prime_count"])
    b = 1 << 90
    root = math.isqrt(2 * b * b)
    assert root**2 < 2 * b * b < (root + 1) ** 2
    den = 6 * b * 10**10
    num = b * 10**10 + 6 * root

    def level(n):
        v = n * num % den
        return min(v, den - v)

    order = sorted(range(l, h + 1), key=level)
    gap = min(level(j) - level(i) for i, j in zip(order, order[1:]))
    assert gap > 12 * h
    result = {"min_gap": str(gap), "error_bound": 12 * h, "lo": l, "hi": h}
    for k, m in [("PI_all", 1), ("PI_coprime210", 210)]:
        pos = neg = wins = 0
        for n in order:
            if math.gcd(n, m) > 1:
                continue
            if primes[n - l]:
                wins += neg
                pos += 1
            else:
                neg += 1
        total = pos * neg
        assert abs((2 * wins - total) / total - float(row[k])) < 1e-14
        result[k] = {"wins": wins, "pairs": total, "PI": (2 * wins - total) / total}
    return result


if __name__ == "__main__":
    with (here / "irrational_windows.csv").open() as f:
        out = [check(r) for r in csv.DictReader(f) if r["alpha"] == "1/6+eps"]
    assert len(out) == 12
    (here / "order-certificate.json").write_text(json.dumps(out, indent=2) + "\n")
    print("Exact ordering, sieve and win counts agree on all 12 windows.")

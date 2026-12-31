#!/usr/bin/env python3
"""
Beatty sequence partition verifier.

For any positive irrational alpha > 1:
  - computes beta = alpha / (alpha - 1), i.e. the number satisfying 1/alpha + 1/beta = 1
  - generates Beatty sequences  B(alpha) = { floor(n*alpha) : n = 1, 2, 3, ... }
                                 B(beta)  = { floor(n*beta)  : n = 1, 2, 3, ... }
  - for every positive integer k in [1..limit], counts how many times k appears
    in exactly one of the two sequences

By Beatty's theorem (Rayleigh, 1894) the answer is always 1 for every k,
i.e. B(alpha) and B(beta) partition the positive integers.

Usage examples
--------------
  python scripts/beatty.py                        # default: phi, limit=60
  python scripts/beatty.py --preset sqrt2         # use alpha = sqrt(2)
  python scripts/beatty.py --alpha 2.5 --limit 80
  python scripts/beatty.py --preset e --limit 100 --show-sequences
"""

import argparse
import sys

from mpmath import e as mpe
from mpmath import floor as mpfloor
from mpmath import mp, mpf
from mpmath import phi as mphi
from mpmath import pi as mppi
from mpmath import sqrt as mpsqrt

# ---------------------------------------------------------------------------
# Precision
# ---------------------------------------------------------------------------


def set_precision(dps: int = 50) -> None:
    mp.dps = max(30, int(dps))


# ---------------------------------------------------------------------------
# Named irrationals  (all > 1)
# ---------------------------------------------------------------------------

PRESETS: dict[str, tuple] = {
    "phi": (lambda: mphi, "golden ratio  phi = (1+sqrt(5))/2  ~ 1.6180339887..."),
    "sqrt2": (lambda: mpsqrt(2), "sqrt(2)                            ~ 1.4142135623..."),
    "sqrt3": (lambda: mpsqrt(3), "sqrt(3)                            ~ 1.7320508075..."),
    "sqrt5": (lambda: mpsqrt(5), "sqrt(5)                            ~ 2.2360679774..."),
    "sqrt6": (lambda: mpsqrt(6), "sqrt(6)                            ~ 2.4494897427..."),
    "e": (lambda: mpe, "Euler's number e                   ~ 2.7182818284..."),
    "pi": (lambda: mppi, "pi                                 ~ 3.1415926535..."),
    "sqrt7": (lambda: mpsqrt(7), "sqrt(7)                            ~ 2.6457513110..."),
}


# ---------------------------------------------------------------------------
# Core functions
# ---------------------------------------------------------------------------


def beatty_sequence(alpha, limit: int) -> list[int]:
    """Return sorted list of floor(n*alpha) for n = 1, 2, ... while the value <= limit."""
    result = []
    n = 1
    while True:
        val = int(mpfloor(mpf(n) * alpha))
        if val > limit:
            break
        result.append(val)
        n += 1
    return result


def count_appearances(alpha, limit: int):
    """
    For each k in [1..limit] count how many of {B(alpha), B(beta)} contain k.

    Returns
    -------
    counts  : dict[int, int]  k -> 0 | 1 | 2
    seq_a   : set[int]        members of B(alpha) up to limit
    seq_b   : set[int]        members of B(beta)  up to limit
    beta    : mpf
    """
    beta = alpha / (alpha - 1)
    seq_a = set(beatty_sequence(alpha, limit))
    seq_b = set(beatty_sequence(beta, limit))

    counts = {k: int(k in seq_a) + int(k in seq_b) for k in range(1, limit + 1)}
    return counts, seq_a, seq_b, beta


# ---------------------------------------------------------------------------
# Display helpers
# ---------------------------------------------------------------------------


def _strip(seq_a: set, seq_b: set, limit: int, width: int = 10) -> str:
    """
    One-line-per-row visual: each integer labelled A (in B(alpha)), B (in B(beta)),
    or ? (in neither / both).
    """
    lines = []
    row = []
    for k in range(1, limit + 1):
        in_a = k in seq_a
        in_b = k in seq_b
        if in_a and not in_b:
            label = "A"
        elif in_b and not in_a:
            label = "B"
        elif in_a and in_b:
            label = "!"  # should never happen for valid irrational alpha
        else:
            label = "?"  # missing
        row.append(f"{k:>4}{label}")
        if len(row) == width:
            lines.append("  " + "  ".join(row))
            row = []
    if row:
        lines.append("  " + "  ".join(row))
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Verify Beatty's theorem: for irrational alpha > 1 and "
            "beta = alpha/(alpha-1), B(alpha) and B(beta) partition the positive integers."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="\n".join(f"  {k:8s}  {PRESETS[k][1]}" for k in PRESETS),
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=None,
        help="Custom positive irrational alpha > 1 (float). Overrides --preset.",
    )
    parser.add_argument(
        "--preset",
        choices=list(PRESETS.keys()),
        default="phi",
        help="Named irrational to use (default: phi).",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=60,
        help="Check partition for integers 1..limit (default: 60).",
    )
    parser.add_argument(
        "--dps",
        type=int,
        default=50,
        help="mpmath decimal digits of precision (default: 50).",
    )
    parser.add_argument(
        "--show-sequences",
        action="store_true",
        help="Print first terms of each sequence and a labelled strip.",
    )
    parser.add_argument(
        "--show-all",
        action="store_true",
        help="Print per-integer count table.",
    )
    args = parser.parse_args()

    set_precision(args.dps)

    # ---- resolve alpha ----
    if args.alpha is not None:
        alpha = mpf(str(args.alpha))
        alpha_label = f"custom {args.alpha}"
        if alpha <= 1:
            print(f"error: alpha must be > 1, got {float(alpha)}", file=sys.stderr)
            sys.exit(1)
    else:
        factory, description = PRESETS[args.preset]
        alpha = factory()
        alpha_label = description

    beta = alpha / (alpha - 1)
    limit = args.limit

    # ---- header ----
    print(f"alpha  = {alpha_label}")
    print(f"       ~ {float(alpha):.15f}")
    print("beta   = alpha / (alpha - 1)")
    print(f"       ~ {float(beta):.15f}")
    check = float(1 / alpha + 1 / beta)
    print(f"1/alpha + 1/beta = {check:.15f}  (expected 1.0, error = {abs(check - 1.0):.2e})")
    print(f"limit  = {limit}")
    print()

    counts, seq_a, seq_b, _ = count_appearances(alpha, limit)

    # ---- summary counts ----
    by_count: dict[int, list[int]] = {0: [], 1: [], 2: []}
    for k, c in counts.items():
        by_count[c].append(k)

    n_once = len(by_count[1])
    n_missed = len(by_count[0])
    n_doubled = len(by_count[2])

    print(f"Integers 1..{limit}  appearing in exactly one sequence : {n_once}")
    if n_missed:
        print(f"  Missed  (in neither sequence) : {n_missed}  -> {by_count[0]}")
    else:
        print("  Missed  (in neither sequence) : 0")
    if n_doubled:
        print(f"  Doubled (in both  sequences)  : {n_doubled}  -> {by_count[2]}")
    else:
        print("  Doubled (in both  sequences)  : 0")

    print()
    if n_once == limit:
        print("Beatty's theorem  VERIFIED -- every integer in [1..limit] appears exactly once.")
    else:
        print("PARTITION FAILED — not all integers appear exactly once.")

    # ---- optional: per-integer table ----
    if args.show_all:
        print()
        print(f"{'k':>5}  {'in B(a)':>7}  {'in B(b)':>7}  {'count':>5}")
        print("-" * 32)
        for k in range(1, limit + 1):
            in_a = "yes" if k in seq_a else "no"
            in_b = "yes" if k in seq_b else "no"
            print(f"{k:>5}  {in_a:>7}  {in_b:>7}  {counts[k]:>5}")

    # ---- optional: sequences + labelled strip ----
    if args.show_sequences:
        preview = min(30, limit)
        a_terms = sorted(seq_a)[:preview]
        b_terms = sorted(seq_b)[:preview]
        print()
        print(f"B(alpha) first {preview} terms:")
        print(f"  {a_terms}")
        print(f"B(beta)  first {preview} terms:")
        print(f"  {b_terms}")
        print()
        print(f"Labelled strip  (A = B(alpha), B = B(beta))  for 1..{limit}:")
        print(_strip(seq_a, seq_b, limit, width=10))


if __name__ == "__main__":
    main()

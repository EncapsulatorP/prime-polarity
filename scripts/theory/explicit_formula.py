#!/usr/bin/env python3
"""
Riemann explicit formula demonstration.

Approximates the Chebyshev psi function

    psi(x) = sum_{p^k <= x, p prime}  log(p)

using the von Mangoldt / Riemann explicit formula:

    psi(x) = x
           - sum_{k=1}^{K} 2 * Re( x^rho_k / rho_k )
           - log(2*pi)
           - (1/2) * log(1 - 1/x^2)        [trivial zeros]

where rho_k = 1/2 + i*gamma_k are the first K pairs of non-trivial zeros of
the Riemann zeta function (0 < gamma_1 < gamma_2 < ...), computed via mpmath.

Each conjugate pair (rho, rho_bar) contributes (in closed form):

    2 * Re( x^rho / rho ) = sqrt(x) * (cos(gamma*ln x) + 2*gamma*sin(gamma*ln x))
                            / (1/4 + gamma^2)

This script compares psi_exact(x) (from a sieve) against psi_approx(x, K)
and shows how accuracy improves as K grows.

Usage examples
--------------
  python scripts/explicit_formula.py                         # default: x-max=100, K=20
  python scripts/explicit_formula.py --x-max 200 --K 50
  python scripts/explicit_formula.py --convergence --x 50   # convergence at x=50
  python scripts/explicit_formula.py --show-components --x 100
  python scripts/explicit_formula.py --x-max 100 --K 30 --csv out.csv
"""
import argparse
import csv
import math
import sys


# ---------------------------------------------------------------------------
# Exact psi from sieve
# ---------------------------------------------------------------------------

def psi_table(x_max: int) -> list[float]:
    """
    Return psi[n] = sum_{p^k <= n} log(p) for n in [0..x_max].
    Builds Lambda (von Mangoldt) values first then cumulates.
    """
    sieve = [True] * (x_max + 1)
    sieve[0] = sieve[1] = False
    for p in range(2, int(x_max ** 0.5) + 1):
        if sieve[p]:
            for m in range(p * p, x_max + 1, p):
                sieve[m] = False
    primes = [p for p in range(2, x_max + 1) if sieve[p]]

    Lambda = [0.0] * (x_max + 1)
    for p in primes:
        log_p = math.log(p)
        pk = p
        while pk <= x_max:
            Lambda[pk] = log_p
            pk *= p

    psi = [0.0] * (x_max + 1)
    acc = 0.0
    for n in range(1, x_max + 1):
        acc += Lambda[n]
        psi[n] = acc
    return psi


# ---------------------------------------------------------------------------
# Non-trivial zeros via mpmath
# ---------------------------------------------------------------------------

def load_zeros(K: int, dps: int) -> list[float]:
    """Return imaginary parts gamma_k of the first K non-trivial zeta zeros."""
    from mpmath import mp, zetazero
    mp.dps = max(30, dps)
    print(f"  Loading {K} non-trivial zeros via mpmath.zetazero ...", flush=True)
    gammas = []
    for k in range(1, K + 1):
        z = zetazero(k)
        gammas.append(float(z.imag))
    return gammas


# ---------------------------------------------------------------------------
# Explicit formula (pure Python / math module for speed)
# ---------------------------------------------------------------------------

def _zero_contribution(x: float, gamma: float) -> float:
    """
    2 * Re( x^rho / rho ) for rho = 1/2 + i*gamma.

    Derivation:
      x^rho = sqrt(x) * exp(i*gamma*ln x)
      x^rho / rho = sqrt(x) * (cos(gamma*ln x) + i*sin(gamma*ln x)) / (1/2 + i*gamma)
      Re(...) = sqrt(x) * (cos(gamma*ln x)/2 + gamma*sin(gamma*ln x)) / (1/4 + gamma^2)
      2*Re(...) = sqrt(x) * (cos(gamma*ln x) + 2*gamma*sin(gamma*ln x)) / (1/4 + gamma^2)
    """
    sqx = math.sqrt(x)
    t = gamma * math.log(x)
    return sqx * (math.cos(t) + 2.0 * gamma * math.sin(t)) / (0.25 + gamma * gamma)


def psi_explicit(x: float, gammas: list[float]) -> float:
    """Approximate psi(x) with K non-trivial zero pairs."""
    if x <= 1:
        return 0.0
    osc = sum(_zero_contribution(x, g) for g in gammas)
    constant = math.log(2.0 * math.pi)
    trivial = 0.5 * math.log(1.0 - 1.0 / (x * x))
    return x - osc - constant - trivial


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Demonstrate the Riemann explicit formula for psi(x) = sum_{p^k<=x} log(p). "
            "Compares the sieve-exact value against the K-zero-pair approximation."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--x-max", type=int, default=100,
                        help="Upper limit for x in the comparison table (default: 100).")
    parser.add_argument("--K", type=int, default=20,
                        help="Number of non-trivial zero pairs to use (default: 20).")
    parser.add_argument("--step", type=int, default=5,
                        help="Step size for x in the comparison table (default: 5).")
    parser.add_argument("--dps", type=int, default=50,
                        help="mpmath decimal precision for zeros (default: 50).")
    parser.add_argument("--convergence", action="store_true",
                        help="Show how psi_approx(x) converges as K increases from 1 to K.")
    parser.add_argument("--x", type=int, default=None,
                        help="Single x value for --convergence and --show-components.")
    parser.add_argument("--show-components", action="store_true",
                        help="Print each zero's individual contribution at --x.")
    parser.add_argument("--csv", type=str, default="",
                        help="Write the comparison table to this CSV path.")
    args = parser.parse_args()

    K = args.K
    x_max = args.x_max
    step = max(1, args.step)

    gammas = load_zeros(K, args.dps)
    print(f"  First 5 zeros: gamma_k = {[round(g, 4) for g in gammas[:5]]}")
    print()

    psi = psi_table(x_max)

    # --- convergence at a single x ---
    if args.convergence:
        x_val = args.x if args.x is not None else x_max
        x_val = max(2, min(x_val, x_max))
        exact = psi[x_val]
        print(f"Convergence at x = {x_val}  (psi_exact = {exact:.6f})")
        print()
        print(f"{'K':>5}  {'psi_approx':>12}  {'error':>12}  {'|error|':>10}")
        print("-" * 48)
        for k in range(1, K + 1):
            approx = psi_explicit(x_val, gammas[:k])
            err = approx - exact
            print(f"{k:>5}  {approx:>12.6f}  {err:>+12.6f}  {abs(err):>10.6f}")
        print()

    # --- per-zero component breakdown at a single x ---
    if args.show_components:
        x_val = args.x if args.x is not None else x_max
        x_val = max(2, min(x_val, x_max))
        exact = psi[x_val]
        constant = math.log(2.0 * math.pi)
        trivial = 0.5 * math.log(1.0 - 1.0 / (x_val * x_val))

        print(f"Zero-pair components at x = {x_val}  (psi_exact = {exact:.6f})")
        print(f"  Main term x               = {x_val:.6f}")
        print(f"  -log(2*pi)                = {-constant:.6f}")
        print(f"  -(1/2)*log(1-1/x^2)       = {-trivial:.6f}")
        print()
        print(f"{'k':>4}  {'gamma_k':>12}  {'contribution':>14}  {'cumul approx':>14}")
        print("-" * 52)
        cumul = x_val - constant - trivial
        for k, (gamma, contrib) in enumerate(
            zip(gammas, [_zero_contribution(x_val, g) for g in gammas]), 1
        ):
            cumul -= contrib
            print(f"{k:>4}  {gamma:>12.6f}  {-contrib:>+14.6f}  {cumul:>14.6f}")
        print(f"  psi_exact (target)        = {exact:.6f}")
        print()

    # --- comparison table over range ---
    xs = list(range(2, x_max + 1, step))
    if x_max not in xs:
        xs.append(x_max)

    rows = []
    for x_val in xs:
        exact = psi[x_val]
        approx = psi_explicit(x_val, gammas)
        rows.append((x_val, exact, approx, approx - exact))

    print(f"Comparison table  (K = {K} zero pairs, x step = {step})")
    print()
    print(f"{'x':>6}  {'psi_exact':>12}  {'psi_approx':>12}  {'error':>10}")
    print("-" * 48)
    for x_val, exact, approx, err in rows:
        print(f"{x_val:>6}  {exact:>12.4f}  {approx:>12.4f}  {err:>+10.4f}")

    max_err = max(abs(r[3]) for r in rows)
    mean_err = sum(abs(r[3]) for r in rows) / len(rows)
    print()
    print(f"Max  |error| over {len(rows)} sampled x in [2..{x_max}]  with K={K}: {max_err:.4f}")
    print(f"Mean |error|                                          : {mean_err:.4f}")

    # --- CSV output ---
    if args.csv:
        with open(args.csv, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["x", "psi_exact", "psi_approx_K", "error"])
            for x_val, exact, approx, err in rows:
                w.writerow([x_val, round(exact, 6), round(approx, 6), round(err, 6)])
        print(f"Wrote comparison table -> {args.csv}")


if __name__ == "__main__":
    main()

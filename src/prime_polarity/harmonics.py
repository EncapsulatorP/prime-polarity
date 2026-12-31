"""Exact limiting statistics for rational rotations of reduced denominator q.

Prime residues become uniform on the units modulo q. Composites become uniform
on all residues. A coprime numerator permutes both populations. The functions
below evaluate their limiting statistics, without sampling a finite interval.

Inputs are intended for modest denominators. Trial division takes O(sqrt(q))
integer operations in the worst case.
"""

from fractions import Fraction
from math import gcd


def _positive(value: int, name: str) -> None:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be a positive integer")
    if value < 1:
        raise ValueError(f"{name} must be a positive integer")


def _shape(n: int) -> tuple[int, int, int]:
    """Return the radical, Euler totient and parity sign of distinct factors."""
    radical, phi, sign = 1, n, 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            radical *= p
            phi -= phi // p
            sign = -sign
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        radical *= n
        phi -= phi // n
        sign = -sign
    return radical, phi, sign


def rational_polarity(q: int) -> Fraction:
    """Return limiting 2*AUC - 1 for the score 2*dist(n/q, integers).

    Higher scores favor primes. Ties receive half credit. For q >= 3 each
    unit at distance level j contributes 4*j/q - 1. Summing over units gives
    the half-totative formula of Dilcher and Vignat, arXiv:1801.09160, Prop. 1.
    The two endpoint cases require separate tie counts.
    """
    _positive(q, "q")
    if q == 1 or q % 4 == 0:
        return Fraction(0)
    if q == 2:
        return Fraction(1, 2)
    r = q if q % 2 else q // 2
    radical, _, sign = _shape(r)
    return Fraction((-sign if q % 2 else sign) * radical, r * r)


def cosine_profile(q: int, k: int = 1) -> Fraction:
    """Return the prime mean of cos(2*pi*k*p/q) in the infinite-prefix limit.

    For d = q/gcd(q,k), the normalized Ramanujan sum is mu(d)/phi(d).
    A zero harmonic alone does not establish independence.
    """
    _positive(q, "q")
    _positive(k, "k")
    d = q // gcd(q, k)
    radical, phi, sign = _shape(d)
    return Fraction(sign if d == radical else 0, phi)


def first_nonzero_harmonic(q: int) -> int:
    """Smallest positive k for which q/gcd(q,k) is squarefree."""
    _positive(q, "q")
    radical, _, _ = _shape(q)
    return q // radical


def first_perfect_harmonic(q: int) -> int:
    """First positive k with absolute cosine profile 1.

    The sign is negative for even q and positive for odd q. These are
    precisely the first occurrences of reduced denominator 2 or 1.
    """
    _positive(q, "q")
    return q // gcd(q, 2)

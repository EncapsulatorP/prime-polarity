# Prime Polarity — Next Steps

The core research question: which generator families produce signals that are both **high-PI** *and* **mutually orthogonal** across primes vs. composites? The current codebase scores individual features; the missing piece is finding a minimal set of features whose information does not overlap.

---

## Phase 1 — Orthogonality Infrastructure (prerequisite for everything else)

The project currently has no way to measure inter-feature orthogonality. Add this first, since it determines whether later phases are producing genuinely new signal or just rotating the same signal.

**1.1 Pairwise correlation matrix**
- Compute Pearson and rank correlation between every scored feature over the same integer range.
- Mask by prime-only and composite-only subsets separately — a feature can be uncorrelated globally but correlated within each class.

**1.2 Orthogonality score**
- Define `orthogonality(f1, f2) = 1 - |rank_corr(f1, f2)|`.
- Add `scripts/pipeline/orthogonality.py --data data/polarity.csv` that outputs a heatmap CSV and flags any feature pair with orthogonality < 0.8 as "redundant."

**1.3 Null baseline**
- Randomly permuted labels → expected PI = 0 with variance 1/√N. Add this as a calibration baseline in `eval.py` so every reported PI comes with a z-score against the null.

---

## Phase 2 — Beatty Sequence Generators

**Beatty's theorem** (Rayleigh 1894): if α is irrational and 1/α + 1/β = 1, then {⌊nα⌋} and {⌊nβ⌋} partition ℕ. This gives a principled way to construct *provably disjoint* generator families.

**Why it matters here**: two Beatty sequences from conjugate (α, β) are structurally orthogonal by construction. If they also carry different prime-separation signal, they are the ideal orthogonal pair this project is searching for.

**Implementation plan**:
- Add `src/prime_polarity/beatty.py`: `beatty_indicator(n, alpha)` returning 1 if n = ⌊k·α⌋ for some k, else 0. Also `beatty_rank(n, alpha)` = k if n is in the sequence. (Standalone demo: `scripts/theory/beatty.py`)
- Test with α ∈ {φ (golden ratio), e, √2, √3, √5, √6}.
- For each α, compute PI of the indicator and the rank features.
- Key hypothesis: if B(φ) and B(φ/(φ-1)) both show PI > 0.2 AND orthogonality > 0.8 with each other and with existing features, that is a publishable finding.

---

## Phase 3 — Bertrand / Prime-Gap Features

**Bertrand's postulate** (Chebyshev 1852): ∀n > 1, ∃ prime p with n < p < 2n. This bounds prime gaps and can be turned into a proximity score that captures *local* prime distribution — orthogonal to the *global* zeta-function features already in the codebase.

**Features to add** in `transforms.py`:
- `bertrand_gap(n)`: distance from n to the nearest prime in (n, 2n), normalized by log(n) per PNT.
- `bertrand_density(n, w)`: prime count in (n, n+w) divided by expected count w/ln(n).
- `cramer_residual(n)`: deviation of the actual prime gap after n from the Cramér model (expected gap ~ log²(n)).

---

## Phase 4 — Explicit Formula Features (Riemann Zeros)

The Riemann explicit formula expresses prime counting as a sum over zeta zeros:

```
ψ(x) = x - Σ_ρ x^ρ/ρ - log(2π) - ½log(1 - x⁻²)
```

Each zero ρ = ½ + iγ contributes an oscillatory term `x^ρ/ρ = x^½ · cos(γ log x + arg(ρ)) / |ρ|`. These oscillatory components form an **orthogonal system** in the L² sense on primes — making them the theoretically strongest candidates for a truly orthogonal basis.

**Implementation plan**:
- Add `src/prime_polarity/explicit_formula.py`. (Standalone demo: `scripts/theory/explicit_formula.py`)
- Load a published table of Riemann zeros γ_k (first 100–1000; available from Odlyzko's tables or LMFDB).
- Implement `explicit_component(n, gamma_k)` = cos(gamma_k · log n) / |ρ_k|.
- Implement `explicit_sum(n, K)` = Σ_{k=1}^{K} explicit_component(n, gamma_k).
- Score individual components and cumulative sums for PI.
- Key hypothesis: the first K explicit formula components form a genuinely orthogonal basis for prime separation, with each new component adding independent PI — and this can be measured directly with the orthogonality score from Phase 1.

---

## Phase 5 — Gram-Schmidt Orthogonal Basis Construction

Once Phases 1–4 exist, add an automated pipeline to find the **minimal orthogonal subset** with maximum joint signal.

**Algorithm**:
1. Start with the highest-PI feature f₁.
2. Project all remaining features onto the subspace orthogonal to f₁ (Gram-Schmidt step in rank space).
3. Pick the residual feature with highest PI.
4. Repeat until PI gain falls below a threshold.

**Output**: an ordered list: "these 4 features together explain 95% of separable signal and are mutually orthogonal to within 0.05."

Add as `scripts/pipeline/find_orthogonal_basis.py --data data/polarity.csv --max-features 8`.

---

## Phase 6 — Statistical Hardening

Current PI values have no confidence intervals. Before claiming orthogonality or signal:

- **Bootstrap CI**: resample integers in each window 1000× → report PI as `0.34 ± 0.02 (95% CI)`.
- **Disjoint window stability**: run over 10+ non-overlapping windows and report the fraction where PI stays above threshold.
- **Bonferroni correction**: with K features tested, require PI z-score > √(2 log K) for significance.

Add all of this to `metrics.py` and expose via `--bootstrap` flag in the CLI.

---

## Phase 7 — Selberg Orthogonality Test

For L-function based features, test the **Selberg orthogonality conjecture**: two primitive L-functions L(s,χ₁) and L(s,χ₂) satisfy

```
Σ_{p≤x} χ₁(p)·χ̄₂(p) / p  →  0  as x → ∞   (when χ₁ ≠ χ₂)
```

This gives a number-theoretic definition of orthogonality that can be empirically measured in the same way PI is measured: compute `selberg_inner_product(chi1, chi2, N)` and check convergence rate against log log N. Add as a diagnostic alongside `dirichlet_projection` in `transforms.py`.

---

## Recommended order

```
Phase 1 (orthogonality score)
  → Phase 2 (Beatty)  +  Phase 3 (Bertrand)   [parallel]
    → Phase 5 (Gram-Schmidt basis)
      → Phase 4 (explicit formula)
        → Phase 6 (bootstrap)  +  Phase 7 (Selberg)  [parallel]
```

**Start with Phase 1.2.** Right now it is impossible to tell from the output whether the 8+ features already in the system provide redundant signal. The orthogonality score is the unlock for every subsequent phase.

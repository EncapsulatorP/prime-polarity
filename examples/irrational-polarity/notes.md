# Irrational prime polarity and Khinchin’s constant

**Research note and proof audit · 31 December 2026**

For the folded phase score, every fixed irrational is neutral on growing prefixes. Two individually neutral scores can nevertheless encode divisibility exactly. A useful classification records the sign and magnitude of the finite-window effect, its sensitivity to matching, and the lowest pair of harmonics that exposes a relation. These quantities answer different questions.

## 1 · What the sign measures

For a coefficient $\alpha$ put $D_\alpha(n)=2\|n\alpha\|$, with distance taken to the nearest integer. Equivalently this is $\arccos(\cos(2\pi n\alpha))/\pi$, the form used in the Lean mean-square calculation. Draw a prime $p$ and a composite $c$ independently and uniformly from a specified set. The [repository](https://github.com/EncapsulatorP/prime-polarity) convention, with half credit for ties, gives

$$
\mathrm{PI}=\Pr[D_\alpha(p)>D_\alpha(c)]-\Pr[D_\alpha(p)<D_\alpha(c)]
=2\,\mathrm{AUC}-1.
$$

Negative PI is prime aversion **in this orientation**. Reversing the score reverses the sign. PI zero alone does not imply equality of distributions.

For a fixed irrational, Vinogradov gives uniform distribution of $\{p\alpha\}$ on the primes. Weyl equidistribution on all integers and zero prime density give the same law on composites. Folding a uniform circle point produces Uniform$[0,1]$. Consequently both score CDFs converge to the same continuous uniform law, and $\mathrm{PI}\to0$ on $[2,X]$ as $X\to\infty$. The same conclusion holds for $[cX,X]$ with fixed $0<c<1$ by subtraction of prefixes, or with a fixed coprimality filter by splitting into residue classes. This gives no uniform rate over $\alpha$ and no guarantee for arbitrary short intervals. In fact an irrational score at exact infinite precision uniquely identifies the positive integer in a finite sample, because equality forces $(n\pm m)\alpha\in\mathbb Z$. The neutral ranking result concerns limiting distributions.

### What was measured

Write $\varepsilon=\sqrt 2\,10^{-10}$. The first study includes every integer from 100,000 to 1,099,999, with 76,122 primes. The restricted column keeps integers coprime to 210. Matching averages the within-cell PI over 480 reduced residues modulo 2,310 and ten blocks of consecutive 100,000 integers. Every retained cell has both primes and composites. The populations and weights change between columns.

| Coefficient | Raw PI | Coprime to 210 | Matched PI |
|---|---:|---:|---:|
| $1/6+\varepsilon$ | −0.360851 | −0.000232 | +0.001971 |
| $1/3+\varepsilon$ | +0.360688 | −0.000232 | +0.001971 |
| $1/2+\varepsilon$ | +0.555442 | +0.039467 | +0.006525 |
| $1/4+\varepsilon$ | −0.000051 | −0.000151 | −0.000171 |
| $1/11+\varepsilon$ | +0.098680 | +0.136689 | −0.002262 |
| $\sqrt 2$ | +0.001287 | +0.001799 | +0.002235 |
| Golden ratio | +0.001922 | +0.002648 | +0.002509 |
| $\pi$ | +0.003112 | +0.004334 | +0.004377 |
| $e$ | +0.001488 | +0.002066 | +0.002115 |
| $\log 2$ | −0.003010 | −0.004170 | −0.004884 |
| $K$ (status open) | −0.001011 | −0.001426 | −0.001229 |

The $1/11$ row illustrates a control that misses the relevant divisor. Filtering by 210 leaves 11 untreated. In the $1/2$ row all odd scores are $1-2n\varepsilon$ in this window, so the residual difference comes directly from integer order. These measurements do not establish statistical significance or an intrinsic ranking of the constants.

### One irrational, both signs

| Inclusive interval | Primes | PI for $1/6+\varepsilon$ | PI after the 210 filter |
|---|---:|---:|---:|
| 100,000 – 1,099,999 | 76,122 | −0.360851 | −0.000232 |
| 3,535,433,906 – 3,535,633,905 | 9,151 | +0.350222 | +0.003203 |
| 7,070,967,812 – 7,071,167,811 | 8,795 | −0.347340 | +0.004774 |

The latter windows deliberately target $n\varepsilon\approx1/2$ and $1$. At a half-turn the folded order reverses. At a full turn it returns. The 12 windows in the CSV were selected to sample this behavior, not to estimate the frequency of each sign over random intervals. A separate integer calculation bounds $\sqrt2$ between consecutive dyadics with denominator $2^{90}$, certifies every adjacent rank gap for this coefficient, and counts exact wins against composites. See the [order certificate](order-certificate.json). The raw first row has 22,474,851,807 wins in 70,327,441,116 comparisons.

For any reduced rational $a/q$ near $\alpha$, the estimate $|D_\alpha(n)-D_{a/q}(n)|\le 2X|\alpha-a/q|$ holds for $n\le X$. Distinct rational levels differ by at least $2/q$. Thus $2qX|\alpha-a/q|<1$ preserves every strict ordering between levels. Equal levels may split. This is a practical screen for continued-fraction approximations to examine. It is a sufficient condition, with no claim of a sharp cutoff.

## 2 · A scale for detecting dependence

Let $C_X(t)$ be the mean of $\cos(2\pi pt)$ over primes $p\le X$. The classical prime Fourier law gives the pointwise limit

$$
g(t)=\begin{cases}
0 & t\notin\mathbb Q,\\
\mu(q)/\varphi(q)&t=a/q\ \text{in lowest terms}.
\end{cases}
$$

Here $\mu$ is Möbius and $\varphi$ is Euler’s totient. See [Cuny, Eisner and Farkas, Lemma 4.1 and (10)](https://arxiv.org/pdf/1701.00101#page=18) with $P(n)=n$, and the [Ramanujan sum evaluation](https://arxiv.org/pdf/1403.4085). A form of the joint prime equidistribution statement appears in [Caragea and Lee, Proposition 7](https://arxiv.org/pdf/2110.07988#page=5).

For irrational $y$ and any real $x$, the folded prime phases are independent in the limiting product-law sense exactly when

$$
x\notin \mathcal O(y)=\{r+sy:r,s\in\mathbb Q,\ s\ne0\}.
$$

Indeed, $\cos(\pi a D_x(p))=\cos(2\pi p a x)$ for every integer $a$. The limiting product moment for modes $a,b$ is $(g(ax+by)+g(ax-by))/2$. Outside the orbit both arguments are irrational for $b\ne0$. The moments with $b=0$ give the actual marginal of $x$. Cosine polynomials are uniformly dense on the folded interval, since the first cosine is one-to-one there and polynomial approximation applies. This establishes the product-law interpretation. Inside the orbit, clear denominators to arrange $ax+by\in\mathbb Z$ with $b\ne0$. Then $ax-by$ is irrational and the product moment is $1/2$. This also proves necessity after folding.

**Detection order.** Suppose $x=r+(u/v)y$ with $r\in\mathbb Q$, coprime integers $u,v$, $u\ne0$, $v>0$. Write $Q=\operatorname{den}(vr)$ in lowest terms. Off the slope $|a|:|b|=v:|u|$ every nonconstant mixed moment vanishes. On that slope compare frequencies $kv$ for $x$ and $k|u|$ for $y$. Both cosines have zero mean and variance $1/2$ in the limit. Their limiting correlation is

$$
\rho_k=g(kvr)=\frac{\mu(d_k)}{\varphi(d_k)},\qquad d_k=Q/\gcd(Q,k).
$$

Each prime power $\ell^j\Vert Q$ needs at least $\ell^{j-1}\mid k$ to make $d_k$ squarefree. So the first nonzero correlation occurs at $k_*=Q/\operatorname{rad}(Q)$, with $\operatorname{rad}(1)=1$. For a single number measuring the earliest mixed test use $\max(v,|u|)k_*$. Take this value to be infinite for independent irrational pairs. The first $|\rho_k|=1$ occurs at $Q/\gcd(Q,2)$ because $\varphi(d)=1$ only at $d=1,2$. Exact alignment occurs at $k=Q$. These are statements about detection by harmonics, not a gradual weakening of exact dependence.

| Pair, with $y$ irrational | Earliest nonzero modes | Limiting correlation there | Underlying relation |
|---|---|---:|---|
| $\sqrt2,\sqrt3$ | None | 0 at all mixed modes | $1,\sqrt2,\sqrt3$ are rationally independent |
| $x=y+1/2$ | $(1,1)$ | −1 | $D_x=1-D_y$ on odd primes |
| $x=2y$ | $(1,2)$ | +1 | $D_x=2\min(D_y,1-D_y)$ |
| $x=y+1/4$ | $(2,2)$ | −1 | The two first cosines have squares summing to 1 on odd primes |
| $x=y+1/9$ | $(3,3)$ | −1/2 | The ninth harmonics agree identically |
| $x=y+1/64$ | $(32,32)$ | −1 | The first 31 equal-frequency tests miss the relation |

For $q\ge2$, $D_{y+1/q}(n)=D_y(n)$ exactly when $q\mid n$. Equality requires congruence of the two arguments up to sign. The negative sign would force $2ny$ rational for $n>0$. This is how a pair of individually neutral phases can detect a divisor.

Pairwise independence also has limits. For $x=\sqrt2+\sqrt3$ the pairs with either summand are independent. Yet the three phases satisfy a linear relation together. Their joint folded points lie on two surfaces, as the third folded coordinate equals either the absolute difference or the fold of the sum of the other two.

## 3 · The exact rational reference

Let $R(q)$ be the limiting PI for a reduced $a/q$. The prime number theorem in fixed arithmetic progressions gives a uniform unit residue for a prime and integer density gives a uniform unrestricted residue for a composite. The numerator permutes both sets. When $q\ge3$ a unit has distance level $j=\min(r,q-r)$ strictly between 0 and $q/2$. It beats $2j-1$ residues and ties two. Its signed win score is $4j/q-1$, so

$$
R(q)=\frac4{q\varphi(q)}\sum_{0\le r<q,\ (r,q)=1}\min(r,q-r)-1.
$$

For odd $m>1$ define $B(m)=(-1)^{\omega(m)+1}\operatorname{rad}(m)/m^2$, with $\omega$ counting distinct prime factors. The complete answer follows.

| Reduced denominator | PI |
|---|---:|
| 1 | 0 |
| 2 | $+1/2$ |
| Odd $m>1$ | $B(m)$ |
| $2m$ with odd $m>1$ | $-B(m)$ |
| Multiple of 4 | 0 |

To derive it, sum the unrestricted distances to get $\lfloor q^2/4\rfloor$, then use inclusion–exclusion. The restricted sum is $\sum_{d\mid q} d\mu(d)\lfloor(q/d)^2/4\rfloor$. The square term cancels the $-1$. Only odd quotients survive. The same arithmetic appears as the half-residue sum in [Dilcher and Vignat, Proposition 1, (7.3)–(7.5)](https://arxiv.org/pdf/1801.09160#page=24). The two small denominators need separate tie counts.

Since $|B(m)|\le1/m$, the most negative limiting PI occurs at denominator 6, giving $-1/3$. The largest positive value is $+1/2$ at denominator 2. Finite-window PI can exceed these asymptotic extrema. An independent residue-count check agreed for all 1,024 tested denominators. The package tests repeat the direct comparisons for the first 64.

The limiting PI function has punctured limit zero everywhere, since $|R(q)|\le2/q$. Its nonzero jumps occur at rationals with $q>1$ and $4\nmid q$. The cosine profile $g$ instead jumps at squarefree denominators. At $1/9$ and $1/18$ both first cosines vanish while PI is $+1/27$ and $-1/27$ respectively. At $1/4$ both first tests vanish, but every odd prime scores $1/2$ and the second cosine is $-1$.

**One more way to erase the apparent bias.** For growing prefixes take $\alpha_N=a/q+\delta_N$ with $N\delta_N\to t\ne0$. At a fixed modulus, partial counts up to $uN$ imply that $(n\bmod q,n/N)$ tends to the appropriate residue law times an independent uniform $U$ on $[0,1]$. Thus the folded limit is $2\|R/q+tU\|$ with $R$ uniform over units or all residues. Both residue laws are invariant under negation, and the fold is even. Replacing $tU$ by a uniform variable on $[-|t|,|t|]$ preserves the folded distribution. Whenever $2|t|$ is a positive integer that interval covers whole periods. Both folded laws become exactly uniform in the limit and PI tends to zero. This moving-prefix statement and the short-window sign changes concern different samples.

## 4 · What survives around Khinchin’s constant

Put $L=\log 2$, $H'_j=\sum_{k=1}^j(-1)^{k-1}/k$ and

$$
t_j=\frac{H'_{2j-1}}{jL}(\zeta(2j)-1),\qquad
A_m=\exp\left(\sum_{j=1}^{m}t_j\right),\quad
K=\exp\left(\sum_{j\ge1}t_j\right).
$$

[Bailey, Borwein and Crandall, equation (1)](https://www.davidhbailey.com/dhbpapers/khinchine.pdf#page=2) identifies this series with Khinchin’s constant. Lean uses the series as the definition. All terms are positive, $A_m$ strictly increases and $\delta_m=K-A_m$ tends to zero through positive values. Throughout the independence claims the first axis is $A_1$, since $A_0=1$.

### One exceptional pair and one global deletion

Each orbit $\mathcal O(y)$ is countable and dense. Two such orbits either coincide or are disjoint by composition of invertible rational-affine maps. For a family of irrational coefficients in distinct orbits, any target lies in at most one orbit. This is the pairwise theorem. For a countable family, the union of all bad orbits and the rationals is countable, so almost every real target is irrational and avoids them all. Every open interval also contains irrational targets that hit any one prescribed orbit. Neither seeing many good approximations nor measuring many decimal digits will identify an exact exception.

A stronger joint statement uses rational linear independence of the coefficients together with 1. If a target $x$ lies in their rational span and is irrational, it has a unique finite representation. Delete any one coordinate with nonzero coefficient. The target then lies outside the smaller span. If it was already outside, no deletion is necessary. If rational, every mixed mode with nonzero coefficient vector on the independent family is irrational, so no deletion is needed and the target keeps its actual, possibly discrete, marginal. This one choice suffices simultaneously for all finite subsets. No particular exception is asserted to exist.

**Counterexample to weakening the hypothesis.** For any irrational $x$, let $B_m=x-1/(m+1)$. Every $B_m$ is irrational, strictly increases to $x$, and fails the independence test against $x$. The rational shifts all land in the same orbit. The formal proof is Phase.shadow_breaks.

### What the transcendence input supplies

Use the complex Schanuel statement described in [OpenAI family 382](https://github.com/openai/math/blob/main/lean/docs/382.md) and [Sutherland’s independent verification](https://math.mit.edu/~drew/schanuel/). Apply it first to $i\pi,L$. Rational linear independence and algebraic exponentials give algebraic independence of $\pi,L$. This implies the local input AlgebraBridge.NoPiLogRelation. For the second input take any finite selection of $f_j=P_j(\pi^2)/L$ rationally independent modulo $\mathbb Q L$. Apply the same statement to $i\pi,L,f_1,\ldots,f_n$. The generated field is contained in $\mathbb Q(i,\pi,L,e^{f_1},\ldots,e^{f_n})$. Its required transcendence degree $n+2$ forces these $n+2$ real generators to be algebraically independent. The needed linear conclusion is AlgebraBridge.ExponentialLift.

Euler’s even-zeta evaluations make $L\log A_m$ a rational polynomial in $\pi^2$ of degree $m$ with nonzero leading coefficient. Descending by degree eliminates any linear relation among these polynomials. The two inputs now imply rational independence of the positive $A_m$ together with 1. The formal file proves this step, including the even-zeta coefficients. It applies the general pair and deletion results to the series limit $K$. This argument neither proves $K$ irrational nor finds an exceptional index. [MathWorld](https://mathworld.wolfram.com/KhinchinsConstant.html) lists the irrationality question as open.

The general deletion result applies to the earlier wider map whenever its family is free modulo constants. For that family the separate analytic argument also includes $\pi,e,e^\pi,\exp(\pi^2/(12L))$, logs of primes and the direct products $T_q$ at odd prime cutoffs. The Lean specialization here is restricted to the Shanks–Wrench family. In particular the even cutoff $T_2=9/8$ could not qualify as an irrational axis.

## 5 · The limits and their breakers

Suppose $u_m\to t$ and $u_m\ne t$ eventually. Bounded intervals contain finitely many rationals of bounded reduced denominator. Thus any rational terms of $u_m$ must escape to large denominators, where $|\mu(q)|/\varphi(q)\to0$. The formal argument proves $q\le2\varphi(q)^2$. The irrational terms contribute zero. For fixed $X$, $C_X$ is continuous. Hence

$$
\lim_{m\to\infty}\lim_{X\to\infty} C_X(u_m)=0,\qquad
\lim_{X\to\infty}\lim_{m\to\infty} C_X(u_m)=g(t).
$$

This needs no transcendence hypothesis and applies to arbitrary punctured approaches, including rational ones. With $u_m=t+\delta_m$, the first order gives zero at every centre. The second gives $+1$ at zero, $-1$ at a half-turn, and zero at a quarter-turn or any irrational. At a quarter-turn doubling the frequency gives the half-turn. For odd $p$, the cosine at $p(\alpha+1/4)$ and the cosine at $p\alpha$ have squares summing exactly to one, with angles in full turns. They cannot behave as independent arcsine variables.

If $u_m=0$ for even $m$ and $u_m=\delta_m$ otherwise, it still converges to zero. The prime-first values alternate between 1 and a subsequence tending to 0. Their outer limit fails to exist. This is why one must control exact returns at a discontinuity.

### The actual adjacent mean square

For $m\ge1$ average $(D_{A_m}(p)-D_{A_{m+1}}(p))^2$ over primes $p\le X$. With the stated independence inputs, taking primes first gives $1/6$ at each fixed $m$. Taking approximation first gives 0 at each fixed $X$ by continuity. Lean derives the $1/6$ by comparing cosine moments to a grid of $N+1$ midpoints whose exact mean square is $(1-(N+1)^{-2})/6$. Uniform polynomial approximation of $\arccos/\pi$ transfers the result to the folded score. This step is proved rather than supplied as a moment assumption.

### A weaker route for the iterated result alone

The following analytic argument is additional to the formal file. It removes the transcendence inputs for the two **iterated** adjacent limits, without claiming independence at each fixed cutoff.

Write $E_m=\log(K/A_m)=\sum_{j>m}t_j$. The odd alternating sums decrease to $L$, and $4^j(\zeta(2j)-1)\to1$ by dominated convergence. Term by term,
$$
\frac{t_{j+1}}{t_j}\le\frac{j}{4(j+1)},\qquad \frac{t_{j+1}}{t_j}\to\frac14 .
$$
Indeed each zeta summand with base $n\ge2$ is multiplied by $n^{-2}\le1/4$. The ratio $E_{m+1}/E_m$ is a weighted mean of these ratios and tends to $1/4$. Its first weight is at least $3/4$ by the geometric bound. In particular
$$
\frac{E_{m+1}}{E_m}\le\frac14\left(1-\frac{3}{4(m+2)}\right).
$$
Since $E_m=O(4^{-m})$ and $E-E^2/2\le1-e^{-E}\le E$ for $E\ge0$, the ratio $\delta_{m+1}/\delta_m$ tends to $1/4$ strictly from below for all sufficiently large $m$.

For a fixed nonzero integer pair $(a,b)$, the frequency $aA_m+bA_{m+1}$ tends to $(a+b)K$. It eventually misses this centre. Otherwise $a+b\,\delta_{m+1}/\delta_m=0$ infinitely often, which contradicts the strict one-sided limit, including the resonant case $a+b/4=0$. Thus every nonconstant prime cosine mode tends to zero in the prime-first iterated sense. Products follow by the sum-to-product identity. For any fixed $m$, prime limits exist first for every cosine polynomial by the prime Fourier law, then for the squared folded distance by uniform approximation and the Cauchy criterion. Applying the same uniform approximation to the outer limit gives the independent uniform integral $1/6$. The reverse order is unchanged. This establishes the two iterated values without deciding the finite-index exceptions. The shipped Lean proof of the folded conclusion takes the stronger finite-family route.

## 6 · Priority and verification boundaries

| Item | Assessment |
|---|---|
| Pointwise prime law and rational residues | Classical Vinogradov, primes in progressions and Ramanujan sums. Equation (10) cited above is already sufficient. |
| Jumps, half-turn, quarter-turn and raw noncommutation | Direct consequences of the pointwise law, continuity and elementary trigonometry. |
| Arithmetic in the rational rank formula | Explicit prior formulas in Dilcher and Vignat. The PI interpretation is a deduction. |
| Orbit criterion, one exceptional pair and one global deletion | Fourier tests, rational-affine equivalence and elementary linear algebra. There are earlier “at most one” results for [different Euler–Briggs constants](https://arxiv.org/pdf/1604.02896#page=3), concerning algebraicity. |
| Specific Shanks–Wrench application and the one-sided gap-ratio argument | No exact match located in the web and arXiv searches using Khinchin, Khintchine, Shanks, Wrench, Schanuel, prime phases, truncations and equidistribution. Priority remains unestablished. |

OpenAI’s Schanuel result is an external mathematical input to the finite-family application. Its independent verification page reports that each targeted challenge passed and a supplementary whole-build replay ran out of memory. The [GLₙ verification report](https://math.mit.edu/~drew/gln/) lists six checks passed and two without verdict as of 30 December. No GLₙ or RH assumption is needed for any qualitative conclusion here. Refinements to prime counts would affect quantitative errors.

**Local verification.** Lean 4.19.0 checked a single file with warnings treated as errors and implicit variable introduction disabled. Six positive Validatron adapter replays and 138 named theorem axiom reports passed. The only axiom dependencies were propext, Classical.choice and Quot.sound. There are no admissions or added axioms in the file. The prime Fourier law and the two transcendence consequences are explicit theorem hypotheses. The PI transfer theorem assumes the two empirical CDF limits. The derivation of those limits from equidistribution, identification of the series with the continued-fraction constant, general probability interpretation, rational rank formula, minimum detection multiplier and additional one-sided ratio proof are paper arguments. The computations are separate reproducibility checks.

At the time of this run the connected Validatron MCP was configured for fixtures. It classified the local run as a qualified observation. It did not issue a server kernel certificate. See the [Lean source, pinned project, local audit and replay](https://github.com/EncapsulatorP/EncapsulatorP.github.io/tree/4cdc5119e3990e4e1570de75aa758c83be867298/proofs/proof-of-annoyance).

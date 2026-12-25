# Which five-neuron noncliques come closest to stability?

This is an exact-arithmetic check of both questions in the [CTLN brief](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample). It also classifies the equality cases and determines the next distinct level of instability at **each** legal parameter pair.

Run `python3 -I run.py` in this directory. Only the Python 3.12 standard library is needed. The last line reports [6,6] for the minimum over legal weights. The same program checks existence at the standard weights on nine vertices. It does not use any order-eight exclusion for that conclusion. This is a computer-assisted argument, with no Lean claim.

## Results and scope

Let α be the largest real part of an eigenvalue of the active Jacobian at a positive equilibrium of a nonclique. For active size m ≤ 5, set

$$
y=\delta/\varepsilon,\qquad s=1+\frac{2(1-\varepsilon)}{\varepsilon+\delta},\qquad
u=\frac{2\alpha-(\delta-\varepsilon)}{\varepsilon+\delta}.
$$

Legality gives y > 1 and s > 1. Over all such induced graphs, allowing each as its own full network, the following statements hold.

1. The minimum u is zero. The number of graph types attaining it for m = 2, 3, 4, 5 is respectively 0, 1, 2, 13. Every listed type attains it at every legal pair. The 13 types on five vertices have 1,164 distinct labelings in total.
2. Write ρ for the real root of ρ³ − ρ − 1 = 0, approximately 1.324718. The **second distinct value** of u is attained by a unique graph up to isomorphism. For 1 < y < ρ it is A below. For y ≥ ρ it is C. Both statements also apply if one restricts to exactly five active vertices.
3. At standard weights, the minimum α is 1/8. The second value lies strictly between 0.189004833794 and 0.189004833795. These are growth rates of unstable modes, measured in inverse model time. Exactly 14 five-vertex types with positive full support have α ≤ 1/5 at these weights.

The minimum bound itself and the shift used below come from [bigdog69-lab, #268](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/268). Here the stronger shift separates the equality cases and the next level. Our nomenclature concerns the induced active matrix. It does not assert that an arbitrary larger network realizes such a support.

## Reduction

Number the vertices from 0. Bit j in mask i is 1 precisely when the arc j → i is absent, with diagonal bits zero. Let N be this matrix and J the all-ones matrix. On a support of size m,

$$
K=I-W=\varepsilon I+(\varepsilon+\delta)N+(1-\varepsilon)J,\qquad
Kx=\theta\mathbf1,\qquad x>0.
$$

A clique has equal coordinate v = θ/[m−(m−1)ε]. A vertex outside that receives all its edges has positive input εv, which excludes that support. The empty support is impossible at positive drive. For every other candidate we only need to study the induced nonclique. Realizing the induced graph alone also shows that every feasible full-support example below can occur. Drive scaling does not affect signs or the spectrum.

Put t = 1+y and w = t−2. Positivity is equivalent to a positive solution of

$$
(I+tN)q=\mathbf1.
$$

Indeed, the active equations have a common positive right side after moving the J term across and dividing by ε, since x > 0. Conversely x = θq/[ε+(1−ε)∑q]. If a row of I+2N strictly dominates another componentwise (weak inequalities with at least one strict one), the same holds for I+tN because t > 2. This rules out a positive q. In the remaining feasibility tests we use the determinant and its column replacements by ones as polynomials in w. Opposite strict signs among two replacements exclude a positive solution even at a singular matrix, since the vector of replacements would equal det(I+tN) q by the adjugate identity.

The active Jacobian is −K. The quantity u is the largest real part of a root of

$$
F(z,s)=\det(zI+I+2N+(s-1)J).
$$

Consequently u ≥ 0 implies α ≥ (δ−ε)/2 > 0, enough to rule out linear stability. We separate even the cases u ≤ 1/5. Indeed the roots of

$$
P(z,b)=\det(zI+3I+5N+bJ),\qquad b=5(s-1)/2
$$

are obtained from those of F by sending z to (5z−1)/2. If u ≤ 1/5, all roots of P have nonpositive real parts. Every coefficient and every leading Hurwitz determinant must then be **nonnegative**. To see this including the boundary, shift the indeterminate by a positive constant, apply the strict Hurwitz criterion and positivity of all coefficients, and pass to the limit. A strictly negative sign anywhere among these tests rules out u ≤ 1/5.

## Exact finite computation

The program traverses all row tuples with diagonal zero and marks the entire orbit of each previously unmarked tuple by simultaneous permutations of both indices. The inner table simply moves each column bit. The number of distinct marked tuples is checked against 2^(m(m−1)). Every graph is classified before the interval is printed.

| m | Graph types | Clique | Row dominance | Negative coefficient | Negative minor | Conflicting replacements | Equality | A–E |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 3 | 16 | 1 | 10 | 4 | 0 | 0 | 1 | 0 |
| 4 | 218 | 1 | 171 | 39 | 5 | 0 | 2 | 0 |
| 5 | 9,608 | 1 | 8,174 | 1,274 | 133 | 8 | 13 | 5 |

The coefficient of degree m−k of det(zI+M) is the sum of order-k principal determinants of M. The coefficients are affine in the multiplier of J by multilinearity and rank one, so evaluations at 0 and 1 suffice. For descending coefficients p₀ = 1, p₁, …, pₘ the order-k Hurwitz matrix has entries p[2j+1−i] with zero-based indices, using zero outside the array. Its determinant has degree at most k in the multiplier of J. Cramer polynomials have degree at most m in w. At degree bound d the program recovers the power coefficients exactly from d+1 integer values using forward differences and the basis binom(X,j). A nonzero polynomial with all coefficients ≥ 0 is strictly positive for X > 0. The negative analogue is used as well. A zero polynomial never counts as a strict sign.

### Equality

For each equality case the program checks strict positivity of the determinant and every replacement for all w > 0. It removes at least one common factor of F(z,1) and F(z,2) of the form z²+3 or z⁴+10z²+5. Affineness in s proves divisibility for every s. Both factors have only imaginary roots because the latter has z² = −5 ± 2√5. All leading Hurwitz minors of the remaining factor are positive for s−1 > 0. This handles multiplicities without any approximation to a root.

The complete five-vertex equality list is given below. Each line is one representative. The program generates these masks itself.

```text
 0   0   8  16   4
 0   4   8   2   2
 2   4   1   1   1
 2   4   1   1   2
 2   4   1   1   8
 2   4   9  17   5
 2  12   9  17   5
 2  28   9  17   5
 2  28   9  17   6
 6   9  10  17   3
 6   9  18  17   3
 6   9  18  20   3
 6  12  24  17   3
```

### The five remaining graph types

For the first two graphs, all determinants in the feasibility test are positive except for a single replacement equal to 1−2w−3w²−w³ = 1+y−y³. Thus both are feasible exactly when y < ρ. At equality a coordinate vanishes. The three other types are feasible for all legal weights. The code checks these identities and the following factorizations. In rows B–E the listed factor multiplies the monic cubic z³ + a z² + d z + e.

| Type | Masks | Factor | (a, d, e) |
|---|---|---|---|
| A | 2, 12, 9, 21, 6 | Full polynomial below | — |
| B | 2, 28, 9, 18, 6 | z²+3 | (5s, −1, 3s) |
| C | 6, 9, 18, 21, 3 | z²+3 | (5s, 5−2s, 21s+2) |
| D | 2, 4, 9, 2, 2 | (z+1)² | (5s−2, 5−2s, 21s−4) |
| E | 6, 12, 19, 5, 11 | z²+3 | (5s, 3−4s, 15s+4) |

$$
F_A(z,s)=z(z^2+3)^2+s(5z^4+30z^2+13).
$$

**A and B.** In their feasible range, legality gives s > 1+2/(y²−1) > 1+2ρ > 3. Then

$$
0 < u_A < 7/(50s) < u_B < 1/10.
$$

The third minor for A at zero shift is −160s². All five minors for A at shift 7/(50s) are positive. At that shift the second minor for the cubic of B is negative. All three cubic minors for B at shift 1/10 are positive for s > 3. The program checks these signs by interpolation. For a degree-m polynomial p, it uses (50s)^m p((z+7)/(50s)). Coefficient j has degree at most j+1 in s. In a term of minor k the indices sum to k(k+1)/2, so k(k+1)/2+k bounds its degree. The variable is s−1, or s−3 for the last constant shift. For that constant shift the degree bound is k.

**C, D and E.** At shift x, the cubic's second minor is

$$
H(x)=8x^3+8ax^2+2(a^2+d)x+ad-e.
$$

For C and D this is strictly increasing for x ≥ 0. On 1/10 ≤ x ≤ 1/5 the shifted leading and constant coefficients are positive. Thus H > 0 implies strict stability of the shifted cubic, H < 0 implies a root to the right of the shift, and H = 0 gives a negative root and an imaginary pair by factoring the shifted cubic. For C the signs at the endpoints are negative and positive. Consequently 1/10 < u_C < 1/5 and H_C(u_C) = 0. For the same interval,

$$
H_D(x)-H_C(x)=-16x^2+(8-40s)x+4s-4<0.
$$

Hence u_D > u_C. In fact 125 H_D(1/5) = 100s−372, giving u_D ≤ 1/5 exactly when s ≥ 93/25. For E the second cubic minor at 1/5 is negative. This completes the ordering, including the strict feasibility boundary of A and B.

At the standard weights s = 3 and y = 2. The second value comes from C. Its u solves u³+15u²+56u−10 = 0 and α = (1+3u)/8. The exact sign test at the two quoted endpoints gives the enclosure. Only the 13 equality graphs and C have α ≤ 1/5 here.

## Upper witnesses and error analysis

| Source | Masks | (ε, δ) | Scale |
|---|---|---|---:|
| [Geneson](https://arxiv.org/abs/2607.21396), parameters from [#5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/5) | 48, 32, 32, 19, 12, 24 | (1/100, 29/2500) | 2,500 |
| [jaykobdetar, #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) | 160, 24, 290, 128, 320, 130, 10, 272, 10 | (1/4, 1/2) | 4 |

Both have unit drive and full support. Each mask tuple has a missing arc, and neither graph has any outside vertex to check. For M = scale · K, the program computes x = scale · M⁻¹1 by Cramer's rule and checks every row and strict positivity. The nine-vertex result is (232,88,400,280,124,16,196,340,196)/1729. For both graphs every leading Hurwitz minor of det(zI+M) is positive. Positive scaling preserves the signs of real parts. All nonempty principal determinants and their replacements by ones are checked for nonvanishing, a stronger test than full-support strictness.

All arithmetic consists of arbitrary-precision integers and rational numbers. All divisions meant to be exact are checked. No tolerance, floating-point decision, random search, stored classification file or numerical eigenvalue calculation enters the certificate. An unclassified graph, a bad sign or a failed arithmetic check raises an exception, including under Python optimization. Intervals are strings. The precision of the decimal enclosure above follows from exact rational endpoint comparisons. Independent review of the argument and implementation remains necessary.

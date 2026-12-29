# Restrictions on single neighbours

A single neighbour in one context is still possible under these tests.
We bound the degree in the reverse direction and exclude a second
single-neighbour step into the remaining context. Both arguments
use the support of the actual nonzero overlaps and allow complex rays.

## 1. The reverse degree

**Proposition 3.116a (reverse degree).** In any realization with |A| = 10 and positive
probabilities, suppose N_B(a) = {b}. Put x = c_a, y = c_b, q = x/y, t = f_A(b),
n = |N_A(b)|. Then
```
2 ≤ n ≤ 6,      x ≤ t(1−t)/(1+15t) ≤ 14/351,
n = 2 ⇒ q > 1/4,      n = 6 ⇒ q > 1/3 and x ≤ 5/189 .
```
For (10,10,10) we further have q > 7/100, and q > 1/14 unless n = 4.

The [round-nine Opus notes](../search/minimality_work/round9/d19e/NOTES.md)
derive n ≤ 6 in dimension 19 and bounds on q (D19E-NB7, D19E-NBTHR).
Here a four-sector inequality gives an independent proof for any
dimension and sharper rational thresholds.

*Proof.* By Proposition 3.83(a,b), 0 < x < y ≤ 1/9 and x ≤ 1/25.
Also n ≥ 2 since a single neighbour in the reverse direction would imply y < x. Split the state into
the four orthogonal vectors s_a g_a, ψ_M, ψ_Y and their residual, with M = N_A(b) ∖ {a}
and Y = N_C(b). Orthogonality follows from triangle-freeness. Their overlaps against g_b are
x/√y, (y−x)/√y, √y and −√y, respectively. Bessel and the reciprocal-sum bound on the last two sectors give
```
q + (y−x)²/[y(t−x)] + 4y/(1−t) ≤ 1.
```
In particular q < 1 − 4x/(1−t). Multiplying by y and taking the discriminant in y gives
1 − 16xt/[(t−x)(1−t)] ≥ 0, the claimed bound on x. The function t(1−t)/(1+15t)
increases up to t = 1/5 and decreases thereafter. For n ≥ 3 we have t ≥ (n−1)/9 ≥ 2/9,
since the 10−n non-neighbours in A have mass at most (10−n)/9,
and for n = 2 we have t ≤ 1/9 + 1/25, giving the stated constants.

The [proof of Proposition 3.116(e)](13-pair-reduction.md) uses only |A| = 10 and the single neighbour hypothesis. Put m(M) = t−x in
its last inequality, multiply by (1−x)/y and square to obtain
```
P(t,q,x) := [3t−1+(1−t)q−2x]² − 8(q−x)(t−x)(1−t) ≤ 0.
```
For t ≥ 5/9 this increases with t, since 3t−1+(1−t)q−2x > 0 and (t−x)(1−t)
decreases. If n ≥ 7, then t ≥ 2/3 and q < 1−12x. But
```
9P(2/3,q,x) = (9−q)(1−q) − 20x + 12xq + 12x² > 0 .
```
For n = 6, 81P(5/9,q,x)/4 = 9x² + 36xq − 14x + 4q² − 28q + 9 decreases in q.
At q = 1/3 this equals (1/3−3x)² > 0, so q > 1/3.
For n = 2 and q ≤ 1/4, the bracket in P is negative up to t = x+1/9. In this range P decreases
with t and q, so P ≥ P(x+1/9,1/4,x) = x(448−423x)/1296 > 0, again impossible.

Finally for (10,10,10), [Theorem 3.94a](19-small-probabilities.md) gives x > 1/132, which implies q ≥ 9x > 3/44.
If q ≤ 7/100 then y ≥ 100x/7 > 25/231, contradicting
q(1−3y)² ≤ (1−x)(1−9y) from Proposition 3.83(b), since the left side exceeds (3/44)·4/9 and the right side is below 1−225/231. For q ≤ 1/14 we have y > 7/66 and
x ≤ 1/126. When n = 3 or 5 write F = t−x. The Bessel inequality implies
```
1 > 3/44 + (7/66)[(13/14)²/F + 4/(1−F)] .
```
The bracket decreases up to F = 13/41 and increases thereafter. For n = 3, F ≤ 2/9,
and for n = 5, F ≥ 4/9 − 1/126. The endpoint values of the right side are
1263/1232 and 44268/42955 respectively, both greater than one. ∎

## 2. Two successive steps

**Proposition 3.116b (no chain of two single-neighbour edges).** In a (10,10,10) realization over ℝ or ℂ in
any dimension, if N_B(a) = {b} then b has at least two neighbours in C.

*Proof.* Suppose also N_C(b) = {z}. Write x=c_a, y=c_b, w=c_z. Then x < y < w by
Proposition 3.83(a). In particular ⟨g_a|g_b⟩=√(x/y), ⟨g_b|g_z⟩=√(y/w) and g_a ⊥ g_z.
The sole two-step path a–b–z gives
```
⟨g_a|E g_z⟩ = √(x/w)(1−3w/2),    ⟨g_b|E g_z⟩ = √(y/w)(1−3w)/2.
```
Project E g_z onto the two orthogonal vectors g_a−√(x/y)g_b and g_b−√y ψ. Their
squared norms are 1−x/y and 1−y. As Eψ=0, Bessel gives
```
w(1−9w) ≥ xy/(y−x) + y(1−3w)²/(1−y).
```
The discriminant in w must be nonnegative, so x(1+11y) ≤ y(1−25y). Therefore
x ≤ 1/121 by (55y−1)² ≥ 0. By Theorem 3.94a, x > 1/132, so
3300y²−121y+1 < 0 and in particular y < 1/40 since this quadratic is positive at 1/40 and increasing thereafter.

We show more generally that N_B(a) = {b}, x ≤ 1/121 and y ≤ 1/40 are already impossible.
Apply [Sections 1–4 of Theorem 3.94a](19-small-probabilities.md) with c=x and N=20. Replace ε ≤ 0.07, β ≤ 0.018 by
ε ≤ 0.075, β ≤ 0.01875. The compression estimate still holds with |j| ≤ 0.14,
since 2−8β ≥ 1.85 and 1/2+(18−81/1.85)β ≥ 0.
Section 3 holds with |γ_i| ≤ 0.15 and t + Γ ≤ 0.65ε. All other constants are unchanged.
With 0.65 replacing 0.64 the final right side of Section 4 is less than 0.215 at c=1/121.

Retain the slack at b from the three estimates on the left. With k=k_b and a_Γ as in Section 4,
the left side 1/5 can be increased by
```
S_b = (p_b−y−0.188)² + (k−1)y² + [a_Γ ξ_k − 2/5 − m(k−3)]y + 1/50 .
```
Indeed the Cauchy–Schwarz step for ∑_v(p_v−c_v)² followed by the tangent with s=0.24
is precisely the sum of linear tangents at (4−s)/20=0.188, leaving the first square.
The remaining terms are the slack in the bound on (k−1)y² and the allowance
(a_Γ−1/10)ξ_k y from dropping Ξ in the last step. All other events still contribute
nonnegative slack.

Here k≥1 by Proposition 3.116a. The bracket is nonnegative for k=1,2, and
at least −0.49 for k=3,…,9 by the same nine rational comparisons. For k≥3 put
F_b = ∑_{i∈N_A(b)∖{a}} c_i ≥ k/9 − x. Step 4 of Theorem 3.94 gives
```
p_b = 6y − 9yF_b − 6x + 4∑_{i∈N_A(b)∖{a}} |⟨g_b|E g_i⟩|²,
```
using ⟨g_a|g_b⟩ = √(x/y). The last term is at most ε, so
p_b−y ≤ (5−k+ε)y + 3x < 0.077. Hence the first square exceeds
0.111² > 0.49/40. Thus S_b ≥ 1/50 for every k. This makes the left side
at least 0.22, a contradiction. ∎

## Verification

The [exact checker](../search/weighted30_min.py) verifies the constants
for the probability bound and the stronger estimate with one retained
term. Run it with `python search/weighted30_min.py`.

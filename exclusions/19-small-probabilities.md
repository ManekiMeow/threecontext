# A nine-event certificate for the smallest probability

**Theorem 3.94a.** Let A be a ten-event context of a three-context GHZ
realization with positive probabilities. Put N=|B|+|C| for the two
other contexts. Every event in A has probability strictly greater
than the corresponding entry below, in any dimension over ℝ or ℂ.

| N | Lower bound | Partitions covered |
|---|---|---|
| 20 | 1/132 | (10,10,10) |
| 21 | 1/200 | (10,10,11) |
| 22 | 1/400 | (10,10,12), (10,11,11) |
| 23 | 1/1050 | (10,10,13), (10,11,12) |

Even with no restriction on |C| the bound is 1/800 for |B|=10 and
1/3000 for |B|=11. This strengthens [Theorem 3.94](13-pair-reduction.md)
and extends it to unequal partner sizes. The lower bound for N=20 rules
out the small-ratio regime in Proposition 3.116(f) since c_a/c_b > 3/44
for **every** pair in (10,10,10), by c_b ≤ 1/9. In particular no event
with a single neighbour b can have c_a ≤ 0.045 c_b. This still leaves
the reverse degrees 2 through 6 to consider at larger ratios.
[Propositions 3.116a–b](20-single-neighbour.md) give further restrictions.

## Setup

Suppose c=c_a is at most the proposed bound for a in A. Remove a and
write X=A∖{a}. Let x run over X, V over B,C and v over B∪C unless
otherwise specified. Use the notation of Theorem 3.94. In particular

    u_x = 1−9c_x,    ε = ∑_x u_x = 9c ≤ 0.07,    s_v = √c_v,
    k_v = |N_A(v) ∩ X|,    f_V(x) = ∑_{v∈N_V(x)} c_v,
    G_x = f_B(x)+f_C(x) = 2/3+γ_x,    d_x = f_B(x)−f_C(x),
    Γ = ∑_x γ_x = ∑_v c_v(k_v−3).

Let P project onto the span of the nine unit vectors g_x. Write
ψ₉=Pψ, D=Π_B−Π_C, J=PEP, Z=PDP, t=tr J, T_V=PΠ_VP and p_v=‖Pg_v‖².
All finite decimals in the proof denote exact rationals.

## 1. A weighted degree bound

Use the following parameters, with m=0.089 for the four finite N cases.

| Case | μ | w | h | r | s |
|---|---|---|---|---|---|
| N=20,21,22 | 13/50 | 5/6 | 47/6 | 0.23 | 0.24 |
| N=23 | 3/10 | 3/4 | 8 | 0.05 | 0.06 |

Put b_k = h/(3+μk), f(k) = kb_k(b_k − 2w),
L = 9 + 6μ + 9μ² + 2w(3+9μ) − 4h and a₀ = f(3) − f(4) > 0. Write ê_x for the coordinate vectors
of ℝ⁹, 1 for the all-ones vector and 1_v for the indicator of N_A(v) ∩ X there. Consider
```
W = −wψ ⊗ 1 − ∑_x s_x g_x ⊗ (3ê_x + μ1) + ∑_v s_v g_v ⊗ b_{k_v}1_v .
```
As in the [weighted norm identity](18-weighted-local.md), every B–C cross term vanishes by triangle-freeness. On each x–v edge the coefficient
inner product is h, and ∑_{v∈V} s_v g_v = ψ. Hence
```
0 ≤ ‖W‖² = 9w² + (1−c)L + ∑_v c_v f(k_v).
```
For ξ_k = (f(3) − f(k))/a₀ − (k−3) and Ξ = ∑_v c_v ξ_{k_v}, this gives
```
Γ + Ξ ≤ H(c) := [9w² + (1−c)L + 2f(3)]/a₀ .
```
For k = 0,…,9 we have ξ_k ≥ 0 and, writing m = 89/1000, for 0 < y ≤ 1/9,
```
(k−1)y² ≥ [2/5 + m(k−3) − ξ_k/10] y − 1/50 .
```
Indeed, after division by y the required lower bound on (k−1)y + 1/(50y)
follows at y = 1/9 for k ≤ 1 and by comparing with 2√((k−1)/50) otherwise.
The accompanying script checks all ten constants by rational arithmetic.

## 2. Integrality and traces

Step 1 of Theorem 3.94 gives, separately for V=B,C,

    tr T_V² + ∑_x f_V(x)² ≥ 2(1−c) + ∑_{v∈V} [(p_v−c_v)² + c_v²(k_v−1)].

Sum and use the degree bound on (k−1)y², ∑_v(p_v−c_v)=4+t−3c/2 and
Cauchy–Schwarz. This gives

    ∑_V tr T_V² + ∑_{x,V} f_V(x)²
      ≥ 4(1−c) + (4+t−3c/2)²/N + 4/5 − N/50 + mΓ − Ξ/10.

By step 2 of Theorem 3.94, T_B+T_C=P/2+(3/2)ψ₉ψ₉†+J and T_B−T_C=Z, so
```
∑_V tr T_V² ≤ 3 − 9c/4 + 9c²/8 + t/2 + (‖J‖_F² + ‖Z‖_F²)/2 .
```
We claim ‖J‖_F² + ‖Z‖_F² ≤ 7ε/8 − (5/18)t₋² where t₋ = max(0,−t).
Take an orthonormal eigenbasis of Z on ran P. For one such unit vector r with eigenvalue z,
set j = ⟨r|E|r⟩, d = ‖PEr‖², β = ‖Er‖². Then j² ≤ d ≤ β ≤ ε/4 ≤ 0.018, |j| ≤ 0.14.
By P(ED+DE)P = Z, z = 2 Re⟨Er|Dr⟩. Also D² = I − (Π_B + Π_C − I)² and
(Π_B + Π_C − I)r = Er − r/2 + (3/2)ψ⟨ψ|r⟩, so ‖Dr‖² = 3/4 + j − β − (3/4)|⟨ψ|r⟩|².
Removing the P-component in the inner product and applying Cauchy–Schwarz gives
```
(1−2j)² z² ≤ 4(β−d)(3/4 + j − β − z²).
```
For j ≤ 0 this gives z² ≤ 3(β−d), so d + z² ≤ (7/2)β − (5/2)j².
For j > 0,
```
d + z² ≤ d + 4(β−d)(3/4+j−β)/[(1−2j)²+4(β−d)] .
```
The right side decreases in d, since 4(3/4+j−β)(1−2j)² ≥ 4(3/4−0.018)(1−0.28)² > (1+4·0.018)². At d = j² the right side is at most (7/2)β, since
```
((7/2)β−j²)(1−4j+4β) − 4(β−j²)(3/4+j−β)
 = β/2 + 2j² + 8j³ − 18βj + 18β² − 8βj²
 ≥ β/2 + 1.85j² − 18βj + 18β² ≥ 0
```
by completing the square, leaving β[1/2+(18−81/1.85)β] ≥ 0 for β ≤ 0.018. Summing over the eigenbasis proves the claim,
since ∑β = ε/4 and the sum of j² over j ≤ 0 is at least t₋²/9.

## 3. Sector estimate

Step 3 of Theorem 3.94 gives |γ_x| ≤ √(ε/(1−ε))/2 ≤ 0.14
and t + Γ ≤ ε/2 + ∑_x u_x γ_x ≤ 0.64ε. Locally omit x from u, γ, d, G.
The three-sector harmonic bound (used in Theorem 3.17) is
(1−u)[4G/(G²−d²)+1/(1−G)] ≤ 9. Since 8−9G+u ≥ 2−9·0.14 > 0, this implies
```
d² ≤ uG − G(3γ−u)²/(8−9G+u).
```
For γ ≥ 0, G/(8−9G+u) ≥ 0.3, so γ²+d²−2u/3 ≤ γ²+uγ−0.3(3γ−u)² ≤ 0.9u²
by completing the square. For γ ≤ 0 the ratio is at least 1/9, giving γ²+d²−2u/3 ≤ 0.
Thus ∑_{x,V} f_V(x)² ≤ 2 + (2/3)Γ + ε/3 + 0.45ε².

## 4. Combining the estimates

Substitute these bounds in the inequality of Section 2 and collect terms,

    16/N − 1/5 − N/50
      ≤ (1/2−8/N)t + (2/3−m)Γ + Ξ/10 + (7/4+12/N)c + 9c²/8
        + (7/16+1/3)ε + 0.45ε² − (5/36)t₋² − (t−3c/2)²/N.

Use t₋² ≥ −2rt−r² and (t−3c/2)² ≥ −2s(t−3c/2)−s². Write

    a_t = 1/2 − 8/N + 5r/18 + 2s/N,    a_Γ = 2/3 − m − a_t.

We have a_t>0 and a_Γ>1/10. Use t≤0.64ε−Γ, then Γ+Ξ≤H(c) and Ξ≥0.
This yields

    16/N − 1/5 − N/50
      ≤ 0.64a_t ε + a_Γ H(c) + (7/4 + (12−3s)/N)c + 9c²/8
        + (7/16+1/3)ε + 0.45ε² + 5r²/36 + s²/N.

The right side increases in c since L<0 and ε=9c. Here are strict
rational upper bounds at the proposed endpoints.

| N | Left side | Right side less than |
|---|---|---|
| 20 | 1/5 | 0.1992 |
| 21 | 16/21−0.62 | 0.1403 |
| 22 | 16/22−0.64 | 0.0858 |
| 23 | 16/23−0.66 | 0.0350 |

Each contradicts the preceding inequality, proving the bounds for N=20,…,23.

## 5. One small partner suffices

Let n=|B|=10 or 11. Suppose c ≤ 1/800 or c ≤ 1/3000 respectively. Use (μ,w,h) = (3/10,3/4,8)
and m = 2/25. The tensor estimate of Section 1
Γ + Ξ ≤ H(c) applies unchanged as both B and C have total probability one.
For k = 0,…,9 and 0 < y ≤ 1/9 the same ten numerical comparisons give
```
(k−1)y² ≥ [4/n + m(k−3) − ξ_k/10] y − 2/n².
```
Write δ_x = f_B(x)−1/3, γ_B = ∑_x δ_x = ∑_{v∈B} c_v(k_v−3), and Ξ_B = ∑_{v∈B} c_v ξ_{k_v}.
By the sector estimate, δ_x² = (γ_x+d_x)²/4 ≤ u_x/3 + 0.45u_x², so |δ_x| ≤ 1/4.
Also d_x² ≤ (2/3+0.14)u_x ≤ 0.81u_x, and hence
```
2γ_B = Γ + ∑_x d_x ≤ H(c) − Ξ_B + 2.7√ε.
```
Set R = J + Z, τ = tr R, so T_B = P/4 + (3/4)ψ₉ψ₉† + R/2.
As ‖R‖_F² ≤ 7ε/4 and ⟨ψ₉|R|ψ₉⟩ = c⟨g_a|E+D|g_a⟩ ≤ 3c/2,
```
tr T_B² ≤ 3/2 − 3c/8 + 9c²/16 + τ/4 + 7ε/16.
```
For x ∈ X, the edge formula gives ‖Π_B g_x‖² = 6c_x − 9c_x f_B(x) + r_x
with r_x = 4∑_{v∈N_B(x)} |⟨g_v|E|g_x⟩|² ≤ u_x. Consequently
```
τ = 2 tr T_B − 6 + 3c/2 = −ε/2 − 2γ_B + 2∑_x(u_xδ_x + r_x) ≤ 2ε − 2γ_B.
```
Now use Theorem 3.94(1) just for B. Its right side is at least
```
2(1−c) + (4 + 2τ − 3c)/n + 2/n + mγ_B − Ξ_B/10
```
by the displayed bound on (k−1)y² and ∑_{v∈B}(p_v−c_v)² ≥ (2+τ/2−3c/4)²/n.
Its left side is at most the bound for tr T_B² plus
1 + (2/3)γ_B + ε/3 + 0.45ε². With A₀ = 1/4 − 2/n > 0 and
B₀ = 2/3 − m − 2A₀ > 1/5, substituting the bounds on τ and 2γ_B gives
```
6/n − 1/2 ≤ 2A₀ ε + B₀[H(c)+2.7√ε]/2 + (13/8+3/n)c
            + 9c²/16 + (7/16+1/3)ε + 0.45ε².
```
The right side increases in c. At the stated endpoints it is strictly below 6/n − 1/2,
checked exactly by isolating the radical and squaring. ∎

## 6. A separate sharpening of the 3-path condition

Every two distinct events a,x in a ten-event context A with at most
seven rigid events satisfy Re T_ax > 0. This includes all ten-event
contexts of the four partitions below 33 by Theorem 3.1. At least one
of the remaining eight events has probability below 1/9. Thus
c_a+c_x > 1/9, or equivalently c_a c_x > (1/9−c_a)(1/9−c_x).
The disk in Proposition 3.72(a) is then strictly in the right half-plane.
This strengthens Propositions 3.115(d) and 3.116(d) independently of the
small-probability bound. Proposition 3.13 already guarantees a path
in at least one order through B,C below 33. The extra conclusion here
is strict positivity of the real part of the weighted sum. It need
not follow from path existence alone because of possible cancellations.

## Verification

Run [the rational checker](../search/weighted30_min.py) with
`python search/weighted30_min.py`. It checks the degree inequalities,
the compression and sector constants and the endpoint comparisons.

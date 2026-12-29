# An explicit neighbourhood of the uniform distribution

The [strengthened proof](18-weighted-local.md) gives a radius of 1/200 in the same normalization.

**Theorem 3.28b (first version).** In every thirty-event
three-context GHZ realization, over ℝ or ℂ in any dimension,

    max_x |10 p_x − 1| > 1/10000.

Thus some event probability differs from 1/10 by more than 1/100000.
The proof gives one explicit radius. It makes no claim of optimality.

## Setup

Assume the contrary. Write δ = 1/10000, t_x = 10 p_x, Ψ = √10 ψ and
f_x = √t_x g_x, with g_x the rephased unit ray. Then 1−δ ≤ t_x ≤ 1+δ,
‖f_x‖² = ⟨Ψ,f_x⟩ = t_x, and ∑f_x = Ψ on each context.
All decimal bounds below are rational. Neighbourhoods refer to the
nonzero overlaps.

Use the notation of [the uniform proof](15-uniform-exclusion.md).
For x in A of type (d,e), let S,T sum the f-vectors on its B- and
C-neighbours and write α = ‖S‖², β = ‖T‖². Bessel on the orthogonal
vectors S,T,Ψ−S−T gives

    1 ≥ t_x (1/α + 1/β + 1/(10−α−β)).                              (1)

The residual Ψ−S−T cannot vanish since its overlap with f_x is −t_x.
Here |α−d| ≤ dδ and |β−e| ≤ eδ. If d+e ≥ 10 the last term alone
contradicts (1). For d+e ≤ 9 the expression on the right is at least

    (1−δ)/(1+9δ) · (1/d + 1/e + 1/(10−d−e)).

Among positive integer triples of sum ten, the reciprocal sum is at
least 31/30 except on permutations of (3,3,4) and (2,4,4). The same
six types as in Theorem 3.28a remain. Call (2,4), (4,2) and (4,4)
the boundary types.

## Boundary types

For a boundary event h set U_h = aS + bT − cΨ, with coefficients
(3/4,1/2,1/4) for (2,4), (1/2,3/4,1/4) for (4,2), and
(3/4,3/4,1/2) for (4,4). Since ⟨f_h,U_h⟩ = t_h, we have

    ‖f_h−U_h‖² = (a²−2ac)α + (b²−2bc)β + 10c² − t_h
                ≤ 5δ/2,    hence ‖f_h−U_h‖ < 0.016.                (2)

Let h' in A be another boundary event of type (d',e') and let m,n
count the common neighbours. Then

    |a m/d' + b n/e' − c| < 1/16.

Indeed, in ⟨U_h,f_h'⟩ the sums S,T can be restricted to the common
neighbours. In these two sums replace f_h' by U_h', whose overlaps
with the shared f-vectors are t_z/d' or t_z/e'. Retain the term
−c t_h'. The total error including replacement of all t by 1 is at
most 0.016(1.001+2.13) + 2δ, using ‖f_h'‖ < 1.001 and the bound
(3/4)√(8(1+δ)) < 2.13 on the weighted common-neighbour sum.
For the following choices of orientation the expression is an integer
multiple of 1/16, so it vanishes.

* If h has type (4,4), two such events would need 3(m+n)=8.
  Against type (2,4) we would need 6m+3n=8, also impossible.
* Opposite (2,4) and (4,2) types would need 3m+4n=4 and 4m+3n=4.
* Two (2,4) events satisfy 3m+n=2, so m=0 and n=2.

These statements include the exchanged versions. In particular at
most one (4,4) event occurs in a context, and all boundary events
in that context have the same type.

## Pairs with no common neighbour

For x,y in A with m=n=0 put w_y = g_y − √p_y ψ. The operator E of
Lemma 1.1 obeys ⟨w_y,E g_x⟩ = −3√(p_x p_y)/2 and
‖E g_x‖² = (1−9p_x)/4. The cross term is real. Hence

    ‖E g_x+w_y/6‖² = (1−9p_x)/4 + (1−p_y)/36 − √(p_x p_y)/2
                   ≤ 5δ/18 < 0.0053².                             (3)

These pairs form a matching. Two choices y,y' would give
‖w_y−w_y'‖ < 12·0.0053, whereas its square is
2−(√p_y−√p_y')² > 1. For each neighbour z of x, we have z ⟂ y
and ⟨g_z,E g_x⟩ = ⟨g_z,g_x⟩/2 − 3√(p_z p_x)/2.
The inner product with (3) therefore bounds the deviation of ⟨g_z,g_x⟩
from 3√(p_z p_x)+√(p_z p_y)/3 by 2·0.0053. Consequently

    |⟨g_z,g_x⟩−1/3| ≤ 2·0.0053 + δ/3 < 0.0107,
    |⟨f_z,f_x⟩−1/3| < 0.011.                                    (4)

The overlaps in the second line sum to t_x on each side. Thus x
has type (3,3), and likewise y.

If A contains a boundary event h of type (2,4), any endpoint x of
this matching satisfies 3m+2n=3 for its common counts with h.
Indeed |m/4+n/6−1/4| ≤ 0.016·1.001 + 3.5·0.011 + δ/4 < 1/12
by (2) and (4). Thus x meets one of the two B-neighbours of h.
Each such neighbour u meets at most one matching endpoint in A.
Otherwise three overlaps with f_u, one from h and two from endpoints,
have real parts above 0.48, 0.32 and 0.32 by (2) and (4).
Their sum exceeds t_u, so u needs degree four toward A.
But ‖Π_A f_u‖² > (0.48² + 2·0.32²)/(1+δ) > 0.43, while Bessel
on its C-neighbour sum and the residual of Ψ gives

    ‖Π_A f_u‖² ≤ 1+δ − (1−δ)² · 4/(10−4(1−δ)) < 0.34.

Thus there is at most one pair with m=n=0 when a (2,4) or (4,2)
event occurs.

## Pairs with m,n ≥ 2

Here are squared-norm certificates with enough slack for this perturbation.
For selected rows i in A take real auxiliary weights −M_i on f_i and −w
on Ψ. Each event z in B,C receives v_z according to the selected rows
adjacent to it. Require v_z·v_z' = 0 for events on opposite sides with
disjoint sets of selected neighbours. On an incidence with i require
M_i·v_z = h_{i,X} constant on the side X containing z. Expanding gives

    0 ≤ ‖−Ψ ⊗ w − ∑ f_i ⊗ M_i + ∑ f_z ⊗ v_z‖²
      = 10‖w‖² + ∑ t_i (‖M_i‖² + 2w·M_i − 2h_{i,B} − 2h_{i,C})
                 + ∑ t_z (‖v_z‖² − 2w·v_z).                       (5)

Indeed on any B–C edge the selected neighbourhoods are disjoint, and
the inner products from each selected row sum to t_i on either side.
All coefficients of the at most three t_i below are at most 1000 in
absolute value. All coefficients of the twenty t_z are at most 125 in
absolute value. Thus setting every t to one on the right changes it by
at most (3000+2500)δ = 0.55.

For two rows i,j of types (d,e),(f,g), use the following weights. Each
side lists the vectors for i only, j only, and both, in that order.
Use zero for neither.

| Case | w | M_i, M_j | B | C |
|---|---|---|---|---|
| I | (5,0) | (10,6), (10,−6) | (6,5), (6,−5), (9,0) | (6,36/5), (6,−36/5), (258/25,0) |
| II | (2,3) | (6,2), (2,9) | (5,0), (0,6), (81/25,132/25) | (7,0), (0,7), (126/25,147/25) |
| III | (4,2) | (8,1), (1,6) | (13/2,0), (0,5), (6,4) | (6,0), (0,4), (264/47,144/47) |

With t set to one the respective expressions in (5) are

    I     −254/5 + d+f + 696(e+g)/25 − 11m − 32736n/625,
    II    −25 + 5d + 21e + 7g − (1408m+2933n)/125,
    III   94 − 39d/4 + 5f − 12e − 29m/4 − 9396n/2209.

If e,g ≤ 3, case I gives at most −1572/625. If i has type (4,4),
then j is not of this type. Order the sides so f ≤ 3. Case III gives
at most −4449/4418. Exchanging sides when necessary, the only other
possibility is d=g=4 and e,f ≤ 3. Case II gives at most −173/25 if
n ≥ 3 and at most −557/125 if e ≤ 2. Exchanging i,j and B,C gives
the same exclusions for m ≥ 3 and f ≤ 2. Every bound is below −0.55.
So only opposite (4,3) and (3,4) types with m=n=2 remain.

These pairs still form a matching. Use the three-row certificate from
[Section 3](15-uniform-exclusion.md#3-the-opposite-pairs-form-a-matching)
in (5). With all t set to one its upper bound −45/49 is below −0.55.
The coefficient bounds above follow by direct substitution for t=0,1,2
in that section's weight formula and for the rows of the displayed table.

## Counting and final contradiction

Use L_A, s_A, v_A, w_A and inequality (2) of
[Section 4](15-uniform-exclusion.md#4-counting-across-contexts).
That lower bound uses only the six degree types and triangle freedom.
For s_A=0 we still have L_A ≤ (10−w_A)/2. When s_A>0 the two
matchings and the negative contributions of boundary pairs give

    L_A ≤ 1 + v_A/2 − binom(s_A,2).

In this case the corresponding summand in the lower bound exceeds
the upper bound by at least 4−2s_A+binom(s_A,2) ≥ 1. The other
differences remain v_A/2+5w_A/2 ≥ 0. Hence all vertices have type
(3,3) and every vertex belongs to the first matching.

Fix a matched pair x,y and any third event u in A. By (3),

    |⟨g_u,(Π_B+Π_C)g_x⟩ − 1/6| ≤ 0.0053 + δ/6 < 0.006.

The inner product is a sum over common neighbours of u,x. Each
term differs from 1/9 by at most 2·0.0107/3 + 0.0107² < 0.008
by (4). With zero or one term its real part is below 0.12. With at
least two it exceeds 0.20. Both contradict the display. ∎


## Verification

The [exact checker](../search/uniform30_robust.py) uses only rational
arithmetic. It checks the coefficient identities for (5), the worst-case
perturbation, and the rounding bounds.

```sh
python search/uniform30_robust.py
```

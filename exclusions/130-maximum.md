# A maximum-probability event has no missing partner on both sides

**Theorem 3.48at.** In any positive (10,10,10) realization let x be an event
of maximum probability, say in A. Every other A event shares a neighbour
with x in B or in C, possibly in both. This holds in every dimension
over either field and in every triangle-free extension.

It suffices to prove the statement for the actual nonzero support.
Use the full projections A,B,C. Write the unit vectors by their event
names, with state coefficients s_i=√p_i. Put Ψ₀=ψψ† and
S=2(A+B+C)−3I−3Ψ₀. We use

    Sψ=0,    ‖Si‖²=1−9p_i,
    ⟨j,Si⟩=⟨j,i⟩−3s_i s_j on an edge.

These follow by triangle freedom, since the projections of i on its
two other contexts have mutually orthogonal support. Put P=p_x,
s=√P, e=1−9P. Every event has probability at least e by summing
the nine other probabilities in its context. Every maximum has
degrees three or four on both sides by [Corollary 3.48aa](117-center.md). Its incident
overlaps have strictly positive real part. Indeed on a contact ij
from a maximum i, the error from 3s s_j has modulus at most
√(e(1−p_j))≤3s s_j, and the overlap is nonzero.

## Equality at a missing partner

Suppose z in A shares no neighbour with x on either side. Then

    3s s_z = |⟨z,Sx⟩| ≤ √(e(1−p_z)).

Thus p_z≤e, so p_z=e, all nine others in A are maxima and

    Sx=−√e (z−√e ψ)/(3s).

Write Ω=ψ/s, α=√e/s, L=‖Ω‖²=1/P=9+α²≤10 and t_j=p_j/P≤1.
Let U and V be the neighbour sets of x in B and C respectively.
We also use U,V for the unweighted vector sums over those sets.
For h in either set the displayed identity gives ⟨h,x⟩=s_h/(3s).
Thus the neighbour mass in each side is 3P. There are exactly three
contacts on either side, all maxima and all of overlap 1/3. Indeed
four contacts would leave at most six non-neighbours and give mass
at least 1−6P>3P since e=p_z>0. Consequently

    2(U+V)=3x+Ω−αz.                                                (1)

Let K comprise the other eight A maxima. By (1), their individual
overlaps with U+V equal 1/2.

## Each k in K meets two of the six

Write m for the number of neighbours of k in U∪V and T for the
total t-mass of all neighbours of k. These neighbours are orthonormal.
The three orthogonal vectors obtained by summing √t_j j on the m
contacts, on the remaining neighbours, and subtracting both sums
from Ω, have squared norms m,T−m,L−T. Their overlaps with k are
1/2,3/2,−1. Thus m≥1 and

    1 ≥ 1/(4m)+9/(4(T−m))+1/(L−T) ≥ 1/(4m)+25/(4(L−m)).

This rules out m≥4. For m=3, subtract from x its projection on the
m shared contacts. This gives another vector orthogonal to the three,
of squared norm 2/3 and overlap −1/6 with k. Adding its cost 1/24
gives 1≥1/12+25/28+1/24, impossible.

Suppose m=1, with sole contact h in U. Then ⟨h,k⟩=1/2.
Write D,F for the sums of √t_j j over the remaining B-neighbours
and all C-neighbours of k, respectively. Set d=‖D‖² and
v=Re⟨V,D⟩. By (1), 2v=d−α Re⟨z,D⟩. For any b in D,

    −α√t_b Re⟨z,b⟩
      ≤ 3√(e t_b) (√(1−9p_b)−√(e t_b)) ≤ (3/2)(1−t_b).

On an edge the first inequality uses the entry formula at b
and Cauchy with z−√e ψ. For a nonedge it follows from t_b≤1.
The second inequality is twice a product bounded by a sum of squares.
Thus 2v≤d+(3/2)(10−L) since ∑_{b∈B}(1−t_b)=10−L.

But the vector

    2(x−h/3)+16(k−h/2)+5(Ω−h)−2V−8D−10F

has squared norm 25L−16d+32v−2257/9 ≤ L+240−2257/9 < 0.
For the expansion, D⊥F by triangle freedom, V⊥F since m=1,
and x is orthogonal to D,F. This excludes m=1.

## The two contacts are on opposite sides

First no h in U has degrees (4,4). Its A contacts are all maxima,
one of overlap 1/3 with x. If there are four, their squared overlaps
sum to at least 1/9+(2/3)²/3=7/27. Four on the C side give cost
at least 1/4 there, and leave at most L−4−(L−6)=2 units of
t-mass outside the two neighbourhoods together. As in the preceding
Bessel argument the residual costs at least 1/2, impossible.

If two different h,h′ in U meet k in K, they share x,k in A.
Their C-neighbours avoid both V and the at least three C-neighbours
of k, disjoint from V since m=2. Thus the union of their C-neighbour
sets has size at most four. The intersection has size at least two,
and at least three if either C-degree is four.

Here is the short weighted pair test ruling this out. Use (1) of
[note 18](18-weighted-local.md) with λ=1/P, the two selected events
h,h′ and the two other contexts in the indicated order. Both selected
t-values are one. In either other context t≤1 and the total shortfall
from one is 10−L. For the two weight choices in that note, the
constant at L=10 and the coefficients of the private, private and shared
masses are

| Choice | Constant | First side | Second side |
|---|---:|---|---|
| I | −254/5 | 1, 1, −9 | 696/25, 696/25, 2064/625 |
| II | −25 | 5, 0, −783/125 | 21, 7, 567/125 |

These are upper bounds after replacing all masses by the corresponding
counts. Indeed the only possible gain comes from the negative shared
coefficient on the first side, costing at most 9(10−L) or
(783/125)(10−L) respectively. The constant term drops by 25(10−L)
or 13(10−L).

If both events have degree three towards one side take that side
second in I. With at least two common contacts on each side this
gives at most −1572/625, impossible for a squared norm. Otherwise
the types must be (4,3),(3,4) in A,C order since (4,4) is excluded.
Use II in this order with at least two common A contacts and three
common C contacts. The upper bound is −173/25. The same proof applies
to V. Thus every k meets one member each of U and V.

## The remaining six rows cannot coexist

Label U as u₁,u₂,u₃. Partition K according to these three neighbours
and let w_i be the sum of the vectors in part i. The three sizes
are n=(3,3,2) after relabelling. Indeed they sum to eight and each
is at most three because u_i also sees x. We have

    ⟨u_i,w_j⟩=(2/3)1_{i=j},       ⟨V,w_i⟩=β_i=n_i/2−2/3.

The first identity uses the state sum and u_i⊥z. The second follows
from (1). Let R project orthogonally off span{x,V}, where V here
is the *one vector* given by the sum. The Gram of the R images
of u₁,u₂,u₃,w₁,w₂,w₃ is

    [ I−11ᵀ/6            (2/3)I+1βᵀ/6 ]
    [ (2/3)I+β1ᵀ/6       diag(n)−ββᵀ/2 ],                         (2)

where 1 is the column of three ones. This uses ‖V‖²=3 and ⟨x,V⟩=1.

For each of the seven C events c outside V, put
p_i(c)=Re⟨c,u_i⟩ and q_i(c)=Re⟨c,w_i⟩, using p here only as a
coefficient. Let T(c)⊆{1,2,3} be the incidence pattern on U. Then

    p_i=0 outside T,       q_i=0 on T,       2∑ p_i=∑ q_i.         (3)

The last identity is (1) evaluated at c. All entries are nonnegative
by positivity on edges from maxima. Thus T cannot be the full set,
and empty T gives all zero entries. Weighted sums with weights √t_c
over the seven positions satisfy

    ∑ √t_c p_i(c)=1,          ∑ √t_c q_i(c)=n_i−β_i=n_i/2+2/3.    (4)

We finish by two squared norms. The only integer distinction is
whether r=|N_C(u₁)∩N_C(u₂)| is zero or positive. Use the row of this
table corresponding to r:

| r | a,b,d,f,g | X,Y | H | J | Z,W |
|---|---|---|---:|---:|---|
| 0 | −72,−8,36,44,−24 | −14,28 | 0 | 35 | 14,28 |
| ≥1 | 14,2,−7,7,−4 | 2,6 | 5 | −6 | −2,6 |

Take two columns

    u = R[a(u₁+u₂)+b u₃+d(w₁+w₂)],
    v = R[f(u₁−u₂)+g(w₁−w₂)].

From (2), ‖u‖²+‖v‖² is respectively 21352/3 and 3839/18.
Assign each c a real coefficient pair B_T as follows:

    B_∅=(0,0),    B₁=(X,Y),   B₂=(X,−Y),    B₁₂=(H,0),
    B₃=(J,0),     B₁₃=(Z,W),  B₂₃=(Z,−W).

The subscript 12 denotes {1,2}, and similarly for the others.
Using (3), the dot product B_T·Re(⟨c,u⟩,⟨c,v⟩) equals

    A(p₁+p₂)+D p₃+E(q₁+q₂)

with (A,D,E) respectively (2240,1904,168) and (70,52,10).
This is a substitution for the seven possible subsets, omitting 12
in the first row. By (4) the weighted sum is 2A+D+13E/3,
respectively 7112 and 706/3.

Finally u₁,u₂ have C-degree three since both have A-degree four.
Thus 6−2r positions see just one of these two and at most 1+r
see neither. In the table X²+Y²=Z²+W². Consequently

    ∑ t_c ‖B_T‖² ≤ (6−2r)(X²+Y²)+rH²+(1+r)J²,

at most 7105 in the first case and 276−19r≤257 in the second.
Subtract from (u,v) the pair of vectors ∑ √t_c B_T c.
Their total squared norm would be at most

    21352/3 − 2·7112 + 7105 = −5/3,
    3839/18 − 2·706/3 + 257 = −7/18,

respectively. This contradiction proves the theorem. ∎

The [checker](../search/degree30/check_no_far_max.py) verifies the
one-contact expansion, the coefficients from note 18 and the two
final squared norms with rational arithmetic. Run it from the root
with `python -S search/degree30/check_no_far_max.py`.

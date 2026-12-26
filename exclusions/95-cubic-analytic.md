# A proof of the cubic exclusion without a graph catalogue

**Theorem 3.27 (analytic proof).** In any three-context GHZ realization, two ten-event
contexts A,B of positive probability cannot have cubic support.
The third context has arbitrary size. The proof uses real parts of
inner products and works over either field. All estimates below are
analytic. In particular four-cycles are allowed from the outset.

## 1. Two elementary facts

Rephase the unit event vectors so their coefficients in the state ψ are
positive. For x in A let p_x be its probability, and P,Q the orthogonal
projections onto the other contexts. Then Px and Qx are orthogonal
by triangle freedom. The vector 2Px+2Qx−x has norm one and inner product
3√p_x with ψ. Hence p_x≤1/9. This holds in every context.

No two rows or two columns of the support matrix H of A,B are identical.
Otherwise merge the two state-weighted vectors by addition and normalize.
All required orthogonalities survive, since identical neighbourhoods
in the other ten-event context preclude a new triangle. This gives
nine events of equal probability 1/9 opposite ten positive events.
For clarity, equality above forces (P+Q)x=(x+ψ)/2 on each of the
nine vectors. On their span perpendicular to ψ, Qv=v/2−Pv, so
‖Qv‖²=‖v‖²/4, using ⟨v,Pv⟩=‖Pv‖². The same holds for P.
Polarization gives ⟨x,Px′⟩=1/12 for distinct rows. But each
opposite column b has exactly three contacts. Indeed, on a contact
⟨b,Qx⟩=0, so ⟨b,x⟩=⟨b,ψ⟩ by the equality above. Summing the
nine x gives 3ψ. Ten triples can cover only 30 of the required
36 row pairs.

## 2. A local quadratic estimate

In the rest of the proof H has all row and column sums three.
Write A and B also for the matrices with these vectors as columns.
Let R=2Π_C−I reflect in the third context, and F=A†RB. For each
row i form the real column vector g=g_i on B with entries

    g_j = Re(F_ij) √(p_j/p_i).

Then ∑g_j=1 and ∑_{j adjacent to i}g_j=−1 since F agrees with
−A†B on incidences. For any real vector v on B,

    ∑_i p_i (vᵀg_i)² ≤ ∑_j p_j v_j²

by contraction of F. Use this with the coordinate vectors and
the rows of H, writing h=Hg. Then

    ∑_i p_i (2‖g_i‖² + ‖Hg_i‖² − 5) ≤ 0.                         (1)

Define the symmetric matrix G=2I+J−HHᵀ, with zero diagonal and row
sums three. Its off-diagonal entries are 1,0,−1 according as the two
rows share 0,1,2 columns. In row i let r be the number of negative
entries, so there are 3+r positive entries. We have r≤3 since each
repeat uses a different pair of the three columns of i.

Let z=Ge_i and c=Hᵀz. Subtract the means on the two parts of B
(contacts and noncontacts of i), using a subscript ∘ to indicate
centering. On the row side center h and z on the nine positions other
than i, giving zero at i. Directly,

    ‖g∘‖² = ‖g‖²−19/21,        ‖h∘‖² = ‖h‖²−1−16/9,
    ‖z∘‖² = 2+2r,              ‖c∘‖² = 24/7−8r/7−40r²/21−(G³)_ii.

Indeed h_i=−1 and ∑h=3. The two sums of c are −2r and 9+2r,
and ‖c‖²=zᵀ(2I+J−G)z=15+4r−(G³)_ii. Since zᵀh=cᵀg,

    z∘ᵀh∘ − c∘ᵀg∘ = (26/21)(1+r).

Apply Cauchy–Schwarz with vectors (h∘,√2 g∘) and (z∘,−c∘/√2).
Putting D_i=‖z∘‖²+‖c∘‖²/2 gives

    (63/26)(2‖g‖²+‖h‖²−5) ≥ (26/7)(1+r)²/D_i − 1,
    D_i = 26/7 + 10r/7 − 20r²/21 − (G³)_ii/2.                 (2)

## 3. No repeated pair

Consider the simple graph of negative entries of G, with degrees r_i.
Write u_i for the number of its edges within the 3+r_i positive
neighbours of i. The number −(G³)_ii/2 counts triangles of negative
sign through i minus those of positive sign. For one negative edge
through i there are at most r_i(3+r_i) choices of the other two
vertices in total. With three negative edges the bound is
binom(r_i,2). The remaining negative triangles are counted by u_i.
Consequently

    D_i ≤ 26/7 + 55r_i/14 + 23r_i²/42 + u_i = D_i^+.

Put L_i=(26/7)(1+r_i)²/D_i^+−1. By (1)–(2), ∑ p_i L_i ≤ 0.
We will show that if any edge is negative, **any nine** L_i have
strictly positive sum. This suffices since ∑p_i=1 and p_i≤1/9.

Write s=∑r_i, b=∑r_i², and a for the omitted vertex's negative
degree. Counting common positive neighbours at the two ends of each
negative edge and bounding a minimum by the mean gives

    ∑ u_i ≤ ∑_{ij negative} (3+min(r_i,r_j)) ≤ (3s+b)/2.

Cauchy–Schwarz on the nine fractions therefore suffices if

    (26/63)(9+s−a)² > 9·26/7 + 55(s−a)/14
                                    + 23(b−a²)/42 + (3s+b)/2,

or equivalently

    2s − 7a/2 + 26(s−a)²/63 − 22b/21 + 23a²/42 > 0.            (3)

Let m=s/2 be the number of negative edges. If m≥5, substitute b≤3s
and a=3. This gives at least 29/9 at s=10 and increases thereafter.
The expression decreases with a for 0≤a≤min(s,3). For m≤4 use

    b = 2m + 2∑ binom(r_i,2) ≤ 2m + 2 binom(m,2).

For m=4 the last bound improves to 18 since four pairwise
intersecting edges would need a common vertex of degree four.
If the edges do not all share one vertex, then

| m | upper bound for b | upper bound for a | lower bound in (3) |
|---|---:|---:|---:|
| 4 | 18 | 3 | 17/9 |
| 3 | 12 | 2 | 11/9 |
| 2 | 4 | 1 | 32/7 |

It remains to consider a star with m=1,2,3 edges and centre x.
All u_i are supported on the 3+m positive neighbours of x and sum
to at most 4m. On the star itself the m leaves each give L_i=35/43,
and the centre gives at least 35/43, by substitution. Elsewhere
L_i=−7u_i/(26+7u_i), zero when u_i=0. For m=2,3 the average
u_i on the 3+m positions is at most 4m/(3+m). Convexity bounds the sum
of any nine L_i below by

    2·35/43 − 5·28/93 > 0  for m=2,
    3·35/43 − 6·7/20 > 0   for m=3.

For m=1 the two rows of the unique repeat have two common columns
and one additional column each. Their two common columns use two
different further rows, since columns are distinct. If four rows
were disjoint from both repeated rows, four other rows besides
the repeated pair would remain to fill the columns. The two
further rows filling the common columns cannot meet either
additional column, since each such contact creates a new repeat
with one of the original rows. Thus the remaining two rows must
both meet both additional columns, a second negative edge.
Hence ∑u_i≤3, with each u_i≤1, giving the
positive bound 35/43−3·7/33. This completes the proof of (3)'s
required consequence in all cases. In particular G is a simple
cubic graph.

## 4. Equality

Now r=0 and (G³)_ii≥0 for every i. Equations (1)–(2) force equality
at every row, since probabilities are positive. Thus (G³)_ii=0,
D_i=26/7 and the Cauchy–Schwarz equality gives

    h∘=z∘/3,        g∘=−c∘/6.

On an incidence c_j=0, since every other row sharing the column has
G-entry zero. Hence g_j=−1/3 there and g_j=1/2−c_j/6 elsewhere.
Apply this also with A,B exchanged. The equalities p_i g_{ij}=p_j g_{ji}
on incidences and connectivity force all probabilities in the pair
equal. Indeed each row shares a column with six other rows, so each
component would require at least seven rows.

Equality in the single-column contractions forces F to be real
orthogonal. In fact each real column has squared norm one while F is
a contraction. Thus A F=R B, and

    F=J/2−(5I+G)H/6,        A†B=H/3.

Since FFᵀ=I, on the orthogonal complement of the constants every
eigenvalue λ of G satisfies (5+λ)²(2−λ)=36. Its only roots in [−3,3]
are 1,−2. Thus G²+G=2I+J, and

    K=A†RA=(H/3)Fᵀ=(J+G−4I)/9.

For any event v of C put y=A†v and T=supp y. The equality AF=RB
implies R A=B Fᵀ, hence B†v=Fᵀy. Triangle freedom therefore gives
(Ky)_i=0 for i in T. If T is nonempty, K[T,T] has a kernel. Since K
is strictly negative on the complement of the constants, this
principal submatrix has no positive eigenvalue. Consequently the
largest eigenvalue of (J+G)[T,T] equals four.

For |T|≤2 the largest row sum is at most three. For |T|=3 with at
most one edge of G, all row sums are at most four, with at least
one strict, so positivity gives spectral radius below four. With two
or more edges the average row sum exceeds four. For |T|≥4 the average
is at least four, with equality only on an independent four-set.
Thus no v covers a G-edge. But ∑_{v in C} yy†=(I+K)/2 has entry 1/9
on each such edge. This contradiction proves the claim. ∎

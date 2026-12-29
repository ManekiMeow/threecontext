# A global star criterion

**Theorem 3.48bp.** In a positive (10,10,10) realization use the
notation of [notes 112](112-signed-paths.md) and [138](138-transfer-stars.md).
Choose event phases to give positive state coefficients. Let H_A=A S² A, r=R_A=‖J_A‖²_F,
J_A=A(BC−CB)A and W_A=tr H_A² for each context. Write W=∑W_A/3,
R=∑R_A and S=2(A+B+C)−3I−3Ψ for the full context projections.
Then in every dimension and over either field the scalar

    Z = W−16R/3 = W_A−16R_A

is independent of the context in the right-hand expression.
If the missing ordered transfers between distinct events fail to form
a star in **any** one context, necessarily

    Z < −2/7,         R > 1/8.                                    (1)

Thus either reversed weak inequality guarantees the star conclusion
of Theorem 3.48bg simultaneously in all three contexts. In particular
this follows if even a single reduced cyclic product has real spectrum,
with no Hermiticity or diagonalizability assumption. Another sufficient
test using only the moments Q,D,C,X of note 102 is

    C−2X−C²/(2C+O) ≤ 1/8,       O=Q/2+3/8−D−C.                    (2)

This is the commutator upper bound in note 112, using Q−L=2C+O.

## Cyclic invariant

Remove the state. On the reduced rank-nine context A let M=ABCA using the reduced projections.
Then I+8M=H_A+4J_A since H_A=I+4(M+M†) there. Therefore

    Re tr (I+8M)² = W_A−16R_A.

Cyclicity of both the linear and quadratic terms proves invariance,
and averaging gives Z. If all eigenvalues of one M are real this
trace is at least 1/9, since tr(I+8M)=1.

## A rank bound from a matching

Suppose the missing transfers in A fail to form a star. A triangle
gives r≥3/32 by note 138, whence 16r−W_A≥1/2 by W_A≤1. Otherwise
there is a matching of two missing transfers. The six remaining
events have total deficit greater than .0054 by (1) of note 138
on three pairs. Hence with η_ij=1−δ_i−δ_j,

    ∑_matching η_ij>1.0054,
    r ≥ (9/4)(.5027)²/(8−.5027) > .07583.

Here the second line uses the matching proof of note 138 with its
actual mean. All decimals here are exact.

Orient each pair so M_ij=0 **in the full event basis**, so
−4 Re(J_A)_ij≥η_ij as in note 138. Let L be the real skew matrix
with −1 on these two positions and 1 on their reverses, zero elsewhere.
Its operator norm is one and its squared Frobenius norm is four. Thus

    Re tr L†J_A > .5027.

Let 1−u be the largest eigenvalue of H_A and P the orthogonal projection
in the full A space off a corresponding unit eigenvector. The squared
Frobenius norm of L−PLP is at most two, by the operator norm bound on
the deleted row and column in this basis. Also

    t=‖P J_A P‖²_F ≤ u/4.

Indeed 4J_A=A[B−C,S]A, and ‖B−C‖_op≤1, ‖SP‖²_F=u. The commutator
identity holds because B and C commute with Ψ and the commutator with A
vanishes on compression. Pair the two orthogonal matrix components
separately. For any positive a,b with a>b, Young's inequality gives

    .5027 < Re tr L†J_A
          ≤ (r−t)/a + t/b + (a/4)‖L−PLP‖²_F + (b/4)‖PLP‖²_F
          ≤ (r−t)/a + t/b + (a+b)/2.

Set a=.36, b=.14. This yields r>.090972−11u/28.

If u≥.038 then W_A≤.962²+.038²=.926888 by majorization, since
H_A is positive semidefinite of trace one. Hence 16r−W_A>2/7
by r>.07583. If u≤.038 then

    16r−W_A > 16(.090972−11u/28) − (1−u)²−u² > 2/7,

by evaluating the decreasing quadratic at .038. This proves Z<−2/7.
Finally, in each of the other contexts W_B≥1/9 by the rank-nine
trace bound. Hence in either the triangle or matching case

    R ≥ r+(1/9−Z)/8 > .07583+(1/9+2/7)/8 > 1/8.

This proves (1). In the word variables of
[note 139](139-robust-commutator.md), the invariant is simply Z=640v−71.
A failure of the star property therefore implies v<99/896. Here v
denotes the full average of the word cbacb, including the state.

## Scope

The numerical s19, wg and ori diagnostics have the left side of (2)
approximately .11232, .11459 and .11103. These values illustrate the
criterion only. A linear version follows by replacing C²/(2C+O) by
2aC−a²(2C+O) for any fixed a, for instance a=1/2. Then (2) becomes

    2C+O−8X ≤ 1/2.

A true non-star therefore costs 2C+O−8X>1/2, in addition to
Z<−2/7 and R>1/8. The argument does not prove that (2) holds
universally.

## Even all the event diagonal transfer equations admit three matchings

**Example 3.48bq.** Here is an exact obstruction to proving the star theorem from projection
geometry and vanishing diagonal transfers alone. Take three real rank-ten
projections with a common state and joint span nineteen. In **each**
context choose ten orthonormal events of positive probabilities with
**every diagonal transfer zero**. Nevertheless two disjoint ordered
transfers vanish in each context. The example fails triangle freedom
at the individual edges and is not a GHZ realization.

### The projections

On the state complement take five common trines and two copies of the
realification of a triple of complex lines in dimension two. In each
complex triple let the three squared overlap moduli be 13/48, with
cyclic product

    λ=−3/32 + i·35/(192√3).

This is possible since |λ|²=(13/48)³ and the three-line Gram has
positive two-by-two principal minors and determinant
1−3(13/48)+2 Re λ=0. Each realified projection has rank two on
four real coordinates, and its cyclic compression is multiplication
by λ on its two-dimensional real range. After adjoining the state we
obtain the desired dimensions. The reduced cyclic trace is
−5/8+4 Re λ=−1.

On the reduced A range, H_A=I+4(M+M†) equals zero on the five trine
coordinates and I/4 on the other four. Here M is the cyclic compression
ABCA. The commutator J=M−M† vanishes on the five trine coordinates
and on the four remaining coordinates takes the form αK, with

    α=35/(96√3),

where K is any real orthogonal skew matrix of order four. Indeed all
orthogonal complex structures are orthogonally conjugate by choosing
paired orthonormal bases. Thus W_A=1/4, R_A=4α²=1225/6912, and the same
holds in both other contexts. In particular the universal star tests
of Theorem 3.48bp need additional input besides the projection ranks,
cyclic traces and span.

### A choice of the ten event coordinates

Write q=3/35, d=√(23/35), v=(1,1,1,1)ᵀ/2. In event coordinates
specify the state column s and the four nontrine columns Z by

    s_i=√q               for i=1,…,4,     Z_top=I+(d−1) vvᵀ,
    s_i=d/√6             for i=5,…,10,    Z_i=−√(2/35) vᵀ.

These five columns are orthonormal, using d²+4q=1. Complete them by
five orthonormal trine columns. The state probabilities p_i=s_i²
are 3/35 on the first four events and 23/210 on the remaining six.
The diagonal values of H_A=ZZᵀ/4 are therefore 8/35 and 1/70,
respectively, equal to 1−9p_i. This gives M_ii=0 for the full
transfer on every event, since its symmetric part is determined
by H_A=I+4(M+Mᵀ)−9ssᵀ.

Let E_ij have a single 1 at (i,j), and write F_ij=E_ij−E_ji.
Use

    K₀=−F_12−F_34,     K₁=F_14+F_23,
    a=36√3/[35(1+d)],     K=a K₀+√(1−a²) K₁.

Here 0<a<1 since d>4/5 and √3<7/4. The two real skew matrices
square to −I and anticommute. Hence K is orthogonal and skew.
The entries of Z K Zᵀ in positions 12 and 34 are both
−a(1+d)/2=−18√3/35, by multiplying the two rank-one corrections.
Thus the two J entries equal −3/16. In these positions the entries
of ZZᵀ are −q, so

    (M+Mᵀ)_ij=(9q−q/4)/4=3/16.

Consequently M_12=M_34=0, as claimed.

### Simultaneous choices and the failure of triangle freedom

Make the same choice of event coordinates in each context, including
the same completion by trine columns. In the complex triples take each
of the three cyclic overlaps equal to the cube root w of λ with
argument in (0,π/3), and in each real trine use three unit vectors
with every pair overlap −1/2. Then in the same internal coordinates
the three cyclic overlaps between the four nontrine parts are all
(Re w)I+(Im w)K. Thus the same calculation of M and the two vanishing
entries applies to each of the three contexts.

The first row has no trine component, so the first event in each
context has overlap q+(1−q) Re w>0 with its counterpart in each of
the other contexts. These three events form a triangle. This shows
that the extra information about individual contacts in a GHZ support
is essential for any universal star conclusion by this route.

From the repository root run `python -S search/degree30/check_global_star.py`
for the rational bounds and the skew-matrix identities of the example.

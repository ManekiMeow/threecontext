# A reflected pair and the exclusion of cubic supports

**Strengthening of Theorem 3.27.** In any three-context GHZ realization with two
ten-event contexts A and B of positive probability, their nonorthogonality graph
cannot be 3-regular. The third context C can have any size. The proof holds over
the reals and the complex numbers, in every dimension.

**Consequence for Corollary 3.28.** In a thirty-event realization at least two
of the three pair supports must be irregular, even with unequal probabilities.
Indeed [Theorem 3.18](04-support-structure.md) forces one of any two regular
pairs to be cubic. All thirty probabilities are positive by Corollary 1.3.

[A separate proof](95-cubic-analytic.md) now excludes all cubic pairs analytically.
The finite input to the original approach below is the cubic catalogue used in
[Theorem 3.27](05-uniform-probabilities.md). A shorter argument below
dispenses with the catalogue when the cubic pair has no four-cycle.

## Reflection bound for an arbitrary pair

Write A and B also for the matrices with the orthonormal event vectors as
columns. Rephase so that As = Bt = ψ with s and t positive and real. Write
pᵢ = sᵢ² and qⱼ = tⱼ². Each distribution has sum one and entries at most 1/9
by [Lemma 1.1](01-basic-bounds.md). Put

    Y = A†B,    Hᵢⱼ = 1{Yᵢⱼ ≠ 0},    S = J − 2H,
    R_C = 2Π_C − I,    F = A† R_C B.

Here J is all ones and Π_C projects onto the span of C. Triangle freedom
makes (A†Π_C B)ᵢⱼ zero on every edge of H. Thus F = −Y on edges and
F = 2A†Π_C B off edges. In particular

    ∑ᵢⱼ sᵢ Sᵢⱼ Fᵢⱼ tⱼ = sᵀ(Y + 2A†Π_C B)t = 3.

For real factors U,V with UVᵀ = S let L = UUᵀ and N = VVᵀ. With D_s and
D_t the diagonal amplitude matrices, expansion gives the exact identity

    ∥A D_s U − R_C B D_t V∥_F² = p·diag L + q·diag N − 6.          (1)

Take the SVD S = W Σ Zᵀ and the balanced factors W√Σ and Z√Σ. Then
L = 2√M and N = 2√M' for M = SSᵀ/4, M' = SᵀS/4. Hence

    3 ≤ p·diag √M + q·diag √M'.                                  (2)

The use of real factors in (1) imposes no reality condition on the rays.

## Exact rational test

For x ≥ 0 let R(x) = (x + 11 − 18/(x+2))/6. It satisfies

    R(x) − √x = (√x − 1)²(√x − 2)² / (6x + 12).

Both M and M' have diagonal 5/2, so diag R(M) = 9/4 − 3 diag (M+2I)⁻¹,
and likewise for M'. Let b(M) be the sum of the **nine smallest** diagonal
entries of (M+2I)⁻¹. Their average is a lower bound for any p-weighted
average because 0 ≤ pᵢ ≤ 1/9 and ∑pᵢ = 1. Applying (2) gives

    3 ≤ 9/2 − (b(M) + b(M'))/3,    hence    b(M) + b(M') ≤ 9/2.   (3)

If equality holds in (3), every intermediate inequality is tight. In
particular, R(M) − √M is positive semidefinite with zero p-weighted diagonal
sum. Positivity of every pᵢ makes it zero, so M has spectrum in {1,4}.
Also (1) vanishes for the balanced factors.

**Finite check for cubic H.** For the 1,165 bicoloured cubic pairs of
Theorem 3.27, 1,163 violate (3). The smallest violating score is
24269/5346. The other two scores equal 9/2 (zero-based indices 402, 407).
Only integer matrices of order ten and rational inverses are needed. The
check depends on completeness of the same nauty catalogue as Theorem 3.27
(`genbg -d3 -D3 10 10`), independently of the older SAT derivations.

**Analytic alternative for a cubic H without four-cycles.** Set
G = 2I + J − HHᵀ, so M = 2I − G + J/2. In this case G is a simple cubic
graph, joining precisely the row pairs with no common neighbour. Use

    f(x) = (44 + 75x − 12x² + x³)/108,
    108(f(x) − √x) = (√x − 1)²(√x − 2)²(x + 6√x + 11).

On the constant vector M has eigenvalue 4 while 2I − G has eigenvalue −1.
On its orthogonal complement the two matrices agree. Thus
f(M) = f(2I − G) + (f(4) − f(−1))J/10. Expanding, using Gᵢᵢ = 0 and
(G²)ᵢᵢ = 3, gives f(M)ᵢᵢ = 3/2 − (G³)ᵢᵢ/108 ≤ 3/2. The same holds for
M'. Equality in (2) is forced, and again the spectrum of M lies in {1,4}.

## The equality case is impossible

Suppose H is cubic, the spectrum of M lies in {1,4}, and (1) vanishes for
the balanced factors. The following argument handles both catalogue exceptions
at once.

1. For G = 2I + J − HHᵀ, the diagonal vanishes and the row sums equal 3.
   On the orthogonal complement of the constants, G has eigenvalues in
   {1,−2}, so G² + G = 2I + J. Each row has sum and sum of squares both
   equal to 3. Its entries are integers, hence all are 0 or 1. In particular
   G is simple cubic. The graph of H is connected since each row shares a
   column with six other rows, and two components of seven rows cannot fit.

2. S is invertible. Vanishing in (1) gives A D_s W = R_C B D_t Z after
   cancelling √Σ. With O = WZᵀ this reads A D_s O = R_C B D_t.
   Taking Gram matrices gives diag(p) O = O diag(q). The singular values
   of S are 2 and 4, so interpolation gives

       O = 7S/12 − SSᵀS/48 = (5S − 2J + GS)/12.

   On an edge ij of H all three G-neighbours of i avoid column j, so
   (GS)ᵢⱼ = 3 and Oᵢⱼ = −1/3. Thus pᵢ = qⱼ on every edge. Connectivity
   makes both distributions uniform. It follows that A O = R_C B,
   F = O and Y = H/3. No assumption on the probabilities in C was used.

3. The reflection compressed to A is

       K = A† R_C A = Y Oᵀ = (J + G − 4I)/9.

   The last equality follows by substituting HHᵀ = 2I + J − G and
   G² + G = 2I + J. K is strictly negative on the complement of the
   constants. For any event z in C let y = A†z, v = B†z and T = supp y.
   Since R_C z = z, we have y = O v and Ky = Yv. Triangle freedom gives
   (Yv)ᵢ = 0 for i in T. If T is nonempty, K[T,T] therefore has a
   nonzero kernel vector. It cannot also have a positive eigenvalue,
   since a two-dimensional nonnegative subspace would meet the complement
   of the constants. Consequently λ_max((J+G)[T,T]) = 4.

4. This forces T to be an independent four-set in G. Sizes at most two
   have maximum row sum at most three. For size three, zero or one edge
   gives spectral radius below four by the row sums and strict positivity
   of J+G, while two or three edges give average row sum above four.
   For size at least four the average row sum is at least the size, with
   equality only for an independent set.

It follows that no z in C covers a G-edge. But A†Π_C A = ∑_{z in C} yy†
equals (I+K)/2, whose entry on each G-edge is 1/9. This contradiction
proves the strengthening. ∎

## A test using all three supports

For a fixed triple the residual in (1) can be bounded from below. For a
positive definite L put

    d_L(I) = min{u†L[I,I]u : ∑uᵢ = 1} = 1/(1ᵀ L[I,I]⁻¹ 1).

For z in C with probability c_z > 0, write I_z and J_z for its neighbours
in A and B. These sets are nonempty and H[I_z,J_z] = 0. Project the matrix
in (1) onto z. After dividing by √c_z (in the positive state phase),
the resulting row is the difference of two affine combinations of rows of
U and V on I_z and J_z. Indeed the coefficients on A are
sᵢ⟨z|aᵢ⟩/√c_z and sum to one, and similarly on B. Their cross inner
product is exactly one because S[I_z,J_z] is all ones. Bessel's inequality
therefore gives

    p·diag L + q·diag N − ∑_{z:c_z>0} c_z (d_L(I_z) + d_N(J_z) − 2) ≥ 6.   (4)

One rational choice is L = 2R(M), N = 2R(M'). These matrices are positive
definite and admit factors with UVᵀ = S. The balanced block Gram matrix is
positive semidefinite, and replacing its diagonal blocks by these larger
matrices preserves that property.

For (10,10,10) add (4) in the three cyclic orders, **collecting each
event's coefficient before optimizing its probability**. In each context
the average of the nine largest coefficients is an upper bound for the
weighted sum. The sum of the three averages must be at least 18. For the
archived [irregular example](../search/best30_support.json) it lies strictly
between 17.881 and 17.882. That graph already had an independent theta
certificate. This checks (4) on one support. Universal coverage remains open.

**Open target.** Can one prove that for every surviving triple of supports
some nonnegative combination of (4) and its cyclic variants fails? The
three multipliers and the Gram factors can be varied. A violation for
every triple would exclude thirty events in every dimension. Passing the
inequality is only a necessary condition.

## Reproduction

Run from the repository root with NetworkX and SymPy installed.

```sh
python search/pair_reflection.py
```

The [checker](../search/pair_reflection.py) verifies the SHA-256 digest and
bipartition of the [published catalogue](../search/uniform30_cubic_results/cubic_pairs.g6),
evaluates (3) on every record, checks the boundary spectra, and evaluates
the cyclic test on the archived example by exact rational arithmetic.

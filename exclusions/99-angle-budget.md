# A fourth and fifth moment bound on all three pairs of angles

**Theorem 3.48e.** In dimension 19, let κ range over the nine reduced
principal cosines of each of the **six ordered** pairs of contexts.
In the notation of [Corollary 3.48b](94-dimension-spectral.md), put
T_j = tr E^j and T = T₂. Then

    D = ∑ (κ² − 1/4)² ≤ 3/2 − T₄ − (4/5)T₅ ≤ 3/2 − (2/5)T₄ < 3/2.       (1)

In particular, on at least one of the three unordered pairs the sum
of the nine squares is less than 1/4. The proof uses all three pairs
together. It requires no symmetry, probability pattern, degree
restrictions or reality assumption.

## 1. Two expressions for the error

On the eighteen-dimensional space W perpendicular to the state let
P_X be the rank-nine reduced projection of context X. Write

    E = ∑_X P_X − (3/2)I,     O = ∑_X ‖(I−P_X) E P_X‖²_F .

For an ordered pair X,Y the contribution to D is

    ‖P_X P_Y P_X − P_X/4‖²_F .

Here and below the Frobenius norm is used. Alternatively for a fixed
X write Y,Z for the other two contexts and put

    A_X = 2P_X−I,      B_X = P_Y+P_Z−I = E−A_X/2.

The eigenvalues of B_X are the pairs ±κ for Y,Z, by the
two-projection decomposition. Thus tr B_X⁵ = 0 and

    D = ∑_X ‖B_X²−I/4‖²_F = 3T − T₄ − 2O.                              (2)

Indeed B_X²−I/4 = E²−(A_X E + E A_X)/2. The subtracted operator is
block diagonal with blocks P_X E P_X and −(I−P_X)E(I−P_X). Its squared
norm is T−2‖(I−P_X) E P_X‖²_F. The three subtracted operators sum
to 2E², proving (2).

## 2. A fifth moment identity

Write S=2E=∑ A_X. For an involution A=A_X use tr A=tr S=0 and
cyclicity of trace. Grouping words by their number of A's gives

    0 = tr(S−A)⁵
      = tr S⁵ − 5 tr S⁴A + 5 tr S³ + 5 tr(S² A S A) − 10 tr S²A.

For example, the two-A words split into five with consecutive A's
on the cycle and five with separated A's. The three-A words always
have a consecutive pair. Summing over X gives

    5 ∑_X tr(S² A_X S A_X) = 2 tr S⁵ − 5 tr S³.

Consequently, in an orthonormal eigenbasis of E with eigenvalues λ_a,

    T₃ − (2/5)T₅
      = (1/32) ∑_X tr(S²(S−A_X S A_X))
      = (1/2) ∑_{X,a,b} (λ_a−λ_b)² (λ_a+λ_b) |(P_X)_{ab}|².             (3)

For the last equality insert ∑_b |(A_X)_{ab}|² = 1, interchange a,b
in half the sum, and use (A_X)_{ab}=2(P_X)_{ab} for a≠b. The weights
on the sums λ_a+λ_b are nonnegative and total O. Indeed
‖E P_X−P_X E‖²_F = 2‖(I−P_X) E P_X‖²_F.

## 3. Two negative deviations cost too much

For distinct indices a,b one has λ_a+λ_b > −1. To see this, every
λ is at least −3/4 by [Corollary 3.48b](94-dimension-spectral.md).
If two negative magnitudes u,v sum to at least one, they contribute
at least 1/2 to the trace identity

    ∑ p(λ) = 3/4,       p(x) = (3/2+x)x².

Indeed p(−u) increases up to u=1, and
p(−u)+p(−(1−u))=1/2. The six largest positive magnitudes, padded
by zeros, must sum to at least one by Theorem 3.48a. By convexity
they contribute at least 6p(1/6), giving at least 7/9 in all.

It follows from (3) that O ≥ −T₃ + (2/5)T₅. In (2) substitute this
and (3/2)T+T₃=3/4 to obtain the first bound of (1). Finally
T₅ ≥ −(3/4)T₄ and T₄ > 0. ∎

## 4. How missing common neighbours enter

Use the full projections Π_X and unit event vectors g_i rephased
so that ⟨ψ,g_i⟩=√p_i. For any ordered pair X,Y put
q_{iY}=‖Π_Y g_i‖². Its contribution to D is exactly

    ∑_{i∈X} (q_{iY} − 1/4 − 3p_i/4)²
      + ∑_{i,j∈X, i≠j} |⟨g_i,Π_Y g_j⟩ − (3/4)√(p_i p_j)|².             (4)

Indeed the operator in §1 is Π_X Π_Y Π_X − Π_X/4 − (3/4)ψψ†
on the full space. Every ordered pair i,j without a common
Y-neighbour contributes (9/16)p_i p_j to (4). Thus the graph
controls part of this angle budget directly, even for complex
overlaps. By [Theorem 3.48f](100-angle-sharp.md) it would suffice
to show that the sum of (4) over the six pairs is at least 11/8.
That lower bound has not been proved.

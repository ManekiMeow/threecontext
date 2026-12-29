# The squared frame on edges and nonedges

In every dimension let Ψ be projection on the state and let
S=2(A+B+C)−3I−3Ψ, using the *full* projections as in note 112.
Write H=S² and δ_i=1−9p_i. We have H_ii=δ_i. The point is to charge
**both ends** of a walk to these deficits. All arguments work on
complex vectors by taking real parts.

## The local charge

For a root i in A and a partner j in B write s=√(p_i p_j),
Y=⟨g_j,g_i⟩. Put u=Bg_i, v=Cg_i. In the notation of the five-column
edge calculation let U,V,z,w be the coefficients at j of
u−Au, v−Av, Cu, Bv respectively. On edges w=0 and on nonedges Y=0.
For all such pairs,

    S_ji = Y+2w−3s,
    H_ji = Y+4w−9s−4U−4V+4z.                                    (1)

These follow by expanding Sg_i=−g_i+2u+2v−3√p_i ψ and then
S²g_i. Thus both entries and all their products with the other
coefficients are available in the existing Gram matrices.

For each ordered degree pair on **edges**, impose

    [|H_ji|²] ≤ [δ_i δ_j],
    [Re s H_ji]² ≤ [p_i δ_j] [p_j δ_i].                           (2)

The first follows from H_ji=⟨Sg_j,Sg_i⟩, the second from Cauchy
on √p_i Sg_j and √p_j Sg_i. All right sides are already recorded.

There is also a three-by-three matrix for each degree on the root
and for each of the two choices L=N_B(i) or L=B∖N_B(i). Let
Δ=∑_{j∈L}δ_j and q=‖u‖², r=‖v‖². Put

    h = (−w+3s+2U+2V−2z, Y−3s−2U+2z, 3w−3s−2V),
    a = (−1,1,1).

Then

    [ Δ (diag(1−q−r,q,r) − p_i aaᵀ) − ∑_{j∈L} Re hh† ] ⪰ 0.      (3)

Indeed g_i−u−v, u, v are mutually orthogonal by triangle freedom
with state coefficients √p_i a. Their inner products against Sg_j
are the entries of h up to conjugation by expansion. Subtract their
state projections, take any linear combination, and use Cauchy
at each j with ‖Sg_j‖²=δ_j. All products Δq, Δr and Δp_i are the
neighbour mass moments of note 112, since on the neighbour set
Δ=d_B−9∑ p_j, and in the whole context ∑ δ_j=1.

This adds no variables. In particular (3) implies both the first
bound of (2) summed over each of the two sets and the same bound on
all linear combinations of S_ji and H_ji. It is useful to retain (2)
separately because it distinguishes the degree on the second root.

In edge_commutator.build the dictionary edge_tables retains the
individual edge blocks. With G,N the returned aggregate dictionaries,
pair_charge.apply(s,G,N,edge_tables) adds the two tests. The checker
audit_pair_charge.py independently recomputes (1) and tests the two
inequalities on H33 and its 51-event refinement with rational arithmetic.
On these controls the mass of a complement uses the true number of
events in B. The checks apply before using the ten-event specialization
of the normalization.

## The sign of the frame on the same pair classes


The light test (2)–(3) works without a spectral decomposition.
With the two-sign moments from note 118 one can keep more information.
Let J act as +1 or −1 on each spectral class of S (marked directions
negative, zeros assigned as in note 118), and vanish on the state.
For g=g_i−√p_i ψ take the seven columns

    √p_i ψ,  g, Sg, S²g, Jg, JSg, JS²g.                         (4)

Record their real Gram of coefficients at j separately on the diagonal,
off the diagonal in A, on B edges and B nonedges. Reflect degrees to
get the C tables. The g coefficient equals 8s+H_ji on the diagonal,
S_ji+2s on edges and −s elsewhere. Thus the first four columns are
known by (1), by the diagonal moments of p_i and q+r, and by subtraction
in A. The three J columns are new.

For fixed first degree, the sum of the three full context tables equals
the Gram with A+B+C inserted. The latter is 3 on the state and
(3I+S)/2 off the state, so this is known from the sign moments in
note 118. In each context the state column is orthogonal to the others.
On the diagonal H_ii+9s=1, so its products give the first moments of
all columns, also known. On B and on the union of the B and C neighbour
sets, the table is bounded above by the ordinary Gram in (4), since
these are orthonormal sets.

On each set L, among the last six columns in (4), use the four
with exponent at most one, namely g,Sg,Jg,JSg. Weight their full Gram
by Δ=∑_{j∈L}δ_j. By Cauchy with Sg_j this dominates the table on L
of the coefficients of Sg,S²g,JSg,JS²g. For example, on a set of
edges this gives [∑|⟨g_j,S|S|g_i⟩|²]≤[δ_iΔ]. For the B neighbour set
the weighted moments without J are the same Δ,p_i,q,r moments used
in (3). The three signed moments are extra variables. For B nonedges
subtract from the full moments. On the diagonal the weight is just the
entry H_ii and for A off the diagonal again take complements.

Finally the A table summed over the root degree on reduced columns
f(S)g, h(S)g equals the average of tr(P_A f(S) P_A h(S))/10,
where P_A=A−Ψ and the average is over choices of A. This is the
kernel of note 118 with its diagonal term put back. In this formula
the ordinary degree brackets are used, before multiplying by 100.

The code signed_paths.apply(s,G,N,dim=dimension19) uses the aggregate
tables of edge_commutator and calls for sign_kernel.apply first.
All expressions are scaled by 100 times the degree averages. All new
variables are stored without the factor 100 and have magnitude at most
one. Indeed for g,Sg,Jg,JSg and the state column the full squared norm
is at most one. For S²g, JS²g on one context this follows from
|⟨Sg_j,Sg_i⟩|², |⟨Sg_j,JSg_i⟩|² ≤ δ_iδ_j and ∑δ_j=1. The weighted
averages use Δ≤1. The checker audit_signed_paths.py verifies the sign
and charge blocks on H33 and its refinement, replacing the whole-context
deficits by their actual values. On those controls S³=S, so all sign
columns can be computed exactly over the rationals. The refinement
uses the negative eigenvalue −1 as a marked class to exercise its
different coordinate. These are tests of the identities independent
of a GHZ realization with all three context sizes ten.

### Resolving the two degrees on an edge

Let V=S|S|. For each unordered pair of endpoint degree labels on
an edge, retain the Gram of the three coefficients S_ji,H_ji,V_ji.
Its first two rows and columns come from (1). Its final diagonal is
bounded above by [δ_i δ_j] by Cauchy, using V=S J S. The three
new entries are invariant under reversal by Hermitian symmetry.
On summing over the other endpoint degree, the entries agree with
the S,V and H,V and V,V entries of the edge lift in (4). This
retains information about which neighbours supply the deficits
in [Proposition 3.48ah](121-large-angle.md).

The implementation pair_charge.link_sign keeps ten times the
uniform ordered pair average of each new product. Each variable
has absolute value at most one. For a fixed first endpoint the sum
of the squared entries in a target context is at most one for S
by contraction of the target projection and (1) of note 116.
For H,V use the deficit product and unit sum of target deficits.
Cauchy gives the mixed bounds. The additional factor ten when
matching the sign tables comes from summing over ten possible
partners. The exact pair-charge control checks the sums including
the two orientations on H33 and its refinement, where V=S.

## Integrating the signed angle inequalities


The function signed_angles.apply(s,entry,dim=dimension19) uses the two
layers of note 118. Split the cosines at 1/2, assigning any equalities
arbitrarily. Keep moments through order six in each coordinate d⁺, d⁻,
each divided by nine. Each stored variable is in [0,1]. The signed
combination of moments of order j is exactly the integral of (2κ−1)^j
from the angle layer. Use interval moment matrices on [0,1] for both
lists. For (2) of [note 120](120-signed-angles.md) integrate the nonnegative differences of counting
functions #{i:x_i>t} against powers of t up to order five. A list x
contributes ∑x_i^(j+1)/(j+1). For (1) and (3) of that note integrate the differences
against powers through order four, using ∫ t^j H(x,t) dt =
∑ x_i^(j+2)/((j+1)(j+2)). The integration intervals have right endpoints
11/10 on the positive side and 3/2 on the negative side. Errors involving
e need only be included up to t=1 since the angle side is then zero.
Use the constant 71/10 in (3) there. Require the interval moment
matrices as in note 118 and include the comparisons at t=0. The checker
audit_signed_angles.py uses exact rational triples of residual lines,
including one with no positive frame eigenvalue and one with nonzero
error e=4/5.

See [note 122](122-incidence.md) for reproduction commands.

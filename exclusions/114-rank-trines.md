# The global rank of the frame defect controls the common trines

**Theorem 3.48w.** For any three orthogonal projections on an n-dimensional
real or complex space, put E=P₁+P₂+P₃−(3/2)I and r=rank E. The space splits
orthogonally into common trine planes and a common reducing subspace of
dimension at most 2r. In particular there are at least

    ⌈n/2⌉ − r

mutually orthogonal common trine planes. This uses the rank of the
**whole operator** E. The bound 9−2r_X of [Lemma 3.74](13-pair-reduction.md)
instead uses the rank of the restriction of E to a single context.

*Proof.* Write A,B,C for the three reflections 2P_i−I and S=A+B+C=2E.
Let V=ran S and M=V+AV. Write k=dim(V∩AV), so dim M=2r−k.
The space M reduces A and S, hence also B+C. Set

    D=(B+C)²−I=S²−SA−AS.

The range of D is contained in M and has dimension at least 2r−2k.
Indeed let J be the inclusion of V and put S₀=J†SJ. Then

    D = [J  AJ] [ S₀²   −S₀ ] [J  AJ]† .
                 [ −S₀    0  ]

The middle matrix is invertible on V⊕V. Multiplication by the outer
matrices loses at most k ranks on either side. Consequently
U=M∩ker D has dimension at most k.

Now enlarge M to M′=M+(B−C)U. This adds at most k dimensions.
To see that M′ reduces all three reflections, use

    (B+C)(B−C)=−(B−C)(B+C),       (B−C)²=3I−D.

Thus both B+C and B−C commute with D and preserve ran D. The space
U is invariant under B+C. Therefore U+(B−C)U is invariant under
both B+C and B−C. Together with ran D this gives M′. Finally S maps
everything into V, so A=S−(B+C) also preserves M′.

On the orthogonal complement of M′, S vanishes. There B+C=−A and
(B−C)/√3 is an isometric involution interchanging the two eigenspaces
of A. Pair an orthonormal basis of the positive eigenspace with its
images under this involution. On each plane A is diagonal with entries
1,−1 and B,C have diagonal −1/2,1/2 and off-diagonal entries ±√3/2.
This is the required common trine decomposition. ∎

## Application to dimension nineteen

**Corollary 3.48x.** Suppose a positive (10,10,10) realization spans
dimension 19. Apply the theorem to the reduced projections off the state,
with n=18. If rank E≤2 then rank E=2, **Q=20**, the nonzero spectrum of E
is {1/2,−1/2}, and there are exactly seven common trine planes. In
particular, with no common trine plane the global rank must be at least
nine. For rank three there must be at least six planes.

Indeed [Theorem 3.76](13-pair-reduction.md) excludes eight common
planes. For rank two, tr E=0 and tr((3I/2+E)E²)=3/4 give the asserted
spectrum and tr E²=1/2. Then Q=39/2+tr E². ∎

### Exact pair geometry in the rank-two case

Retain S and V from the proof. Then S₀ has spectrum 1,−1. For the
reflection A opposite the pair B,C put

    T=J†AJ,    α=tr(S₀ T)/2,    β²=tr(T²)/2.

Since S² is the projection onto V, the identity
tr(P₁E²)=1/4 of [Lemma 1.1](01-basic-bounds.md) gives tr T=0.
Thus T²=β²I and S₀T+TS₀=2αI. If X=(I−JJ†)AJ, then X†X=(1−β²)I.
Consequently in V⊕V⊥ the operator D of the proof has blocks

    [ (1−2α)I   −S₀ X† ]
    [ −X S₀       0    ].

Each pair has seven principal cosines 1/2. Its remaining two satisfy

    4κ²−1 ∈ roots of   z²−(1−2α)z−(1−β²)=0,

taking one copy of each root with multiplicity. Indeed when β<1 the
two columns of X divided by √(1−β²) are orthonormal. The block matrix
has two copies of each root and the rest zero. At β=1 the formula
still holds by direct inspection. The eigenvalues of (B+C)² are the
4κ² with multiplicity two, by the two-projection decomposition. In
particular for β<1 the two exceptional cosines straddle 1/2.

As A ranges over the three choices, ∑α=1 and |α|≤β≤1. Its contribution
to O of [note 102](102-coupled-angles.md) is

    ‖(I−P₁)E P₁‖²_F = ‖[S,A]‖²_F/32 = (1+β²−2α²)/8.

For the last identity the top block of the commutator has squared
norm 8(β²−α²) and the two off-diagonal blocks contribute 4(1−β²)
together. These formulas constrain an entire central spectral case.
The separate [Theorem 3.48aq](127-rank-two.md) excludes it.

## A quantitative bound without a rank assumption

In dimension 19 order the nine values |κ−1/2| decreasingly for any
one pair and write them as a₁,…,a₉. List the eigenvalues λ of E by
decreasing absolute value. For each k from zero to nine,

    2 ∑_{j>k} a_j² ≤ ∑_{j>k} λ_j².

Indeed replace E by its rank-k spectral truncation E_k. The squared
singular values of 2E_k−A are all one apart from at most 2k entries
by the same range calculation as for D. Those of 2E−A are the 4κ²
each repeated twice. By the Frobenius singular-value perturbation
inequality the sum of squared differences of the ordered singular
values is at most 4‖E−E_k‖²_F. Even discarding the largest 2k
deviations from one in the original singular values leaves
8∑_{j>k} a_j². This proves the bound.

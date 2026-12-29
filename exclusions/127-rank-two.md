# The frame defect cannot have rank two

**Theorem 3.48aq.** In any positive (10,10,10) GHZ realization, over
ℝ or ℂ, the frame defect E on the state complement has rank at least
three. Furthermore S=2E has an eigenvalue with

    0 < |s| < 1.

In dimension 19 the upper bound can be taken to be **1/√2 inclusive**.
These conditions exclude the rank-two alternative at Q=20. They leave
higher ranks at that value of Q open.

## Reduction to one operator identity

Work on the span of the events. Let A,B,C denote the full context
projections and Ψ=ψψ†. Extend S by zero on the state, so that

    S = 2(A+B+C) − 3I − 3Ψ.

It suffices to exclude S³=S. Indeed if there is no eigenvalue of
magnitude strictly between zero and one, [Corollary 3.48ag](121-large-angle.md)
forces span 19, with only 1 and −1 nonzero, both simple. Conversely
rank at most two forces span 19. There is a positive eigenvalue by
[Theorem 3.48af](121-large-angle.md), each eigenvalue is greater than
−3 and tr S=−3 times the excess of the dimension over 19. Now apply
[Corollary 3.48x](114-rank-trines.md).

For the stronger conclusion in dimension 19, suppose all nonzero
magnitudes exceed 1/√2. If each sign occurs at least twice, the four
values alone contribute more than six to ∑s²(3+s)=6, by monotonicity
on each sign up to the bounds in [notes 101](101-angle-all.md) and
[106](106-spread.md). If a sign is simple, the corresponding magnitude
exceeds √2 by trace zero and rank at least three. This is impossible
for a positive value. A negative one contributes more than 2(3−√2),
and two positive values contribute more than 3+1/√2 together. This
again exceeds six.

## Which constraints enter the certificate

Assume S³=S, so we are in dimension 19. Enlarge the support to an
arbitrary maximal triangle-free extension between contexts. Added
edges may have zero overlap. Use the uniformly named contexts and
events of [note 103](103-whole.md). This is an average over labels
of the given realization and requires no symmetry of that realization.

Start from the dimension-19 system of [note 112](112-signed-paths.md)
with projection products. In particular it includes [all 95 low-degree
templates](97-global-moments.md), both endpoints of each sampled pair,
the [frame constraints](98-frame-cuts.md), [coupled angles](102-coupled-angles.md)
and [path tests](109-walks.md), including the fifth-moment lower bound
of [note 113](113-fifth-line.md). The degree restrictions and their
dependencies are listed in [note 103](103-whole.md). The newer frame
measures, joint incidence tests and high-moment cuts are not used.

Here are all changes in [rank_two.py](../search/degree30/rank_two.py).
Choose unit event phases so ⟨ψ,g_i⟩=√p_i and put t_i=10p_i,
δ_i=1−9p_i=‖Sg_i‖². Brackets include the indicated profile or degree
indicator, without division by its frequency.

1. **Probability caps.** Apply [Proposition 3.48ah](121-large-angle.md)
   with a=1. A side of degree one costs δ_i≥8/11 and a side of
   degree two costs δ_i≥1/4. Intersect the earlier cap on t_i with
   10/33 and 5/6 respectively. Use this cap in the second moment and
   sector inequalities of `variance19` and the nonedge product bounds
   of `coupled`. These only multiply the slack of a valid cap by
   nonnegative quantities. For low i also require its slack on each
   ordered profile, and multiply it on an edge ij by |⟨g_j,g_i⟩|²
   and by t_j. The original tangent inequalities in `d19` are unchanged.

2. **Compressed words.** For each ordered root degree d in A, up to
   exchange of B and C, and each word w of length at most three in the
   projections, impose

       [Re ⟨w(g_i−√p_i ψ),(S³−S)(g_i−√p_i ψ)⟩] = 0.

   On the state complement the polynomial is 8F³−36F²+52F−24I,
   F=A+B+C. Each product of length at most six is already available.
   In the units of `rootwords`, ten times a reduced entry equals
   ten times its full entry minus [t_i], including for the empty word.

3. **Trace identities.** Since tr S²=tr S⁴=2 and tr S³=tr S⁵=0, use

       Q=20,        16(D+2C)=310,        X=9/4.

   Here C is the trace variable in note 102. Equivalently the Gram
   of the thirty unit events minus identity has spectrum
   2,1,0,(1/2)¹⁶,(−1)¹¹. Its second, fourth and fifth power sums are
   Q, D+2C+Q/2−3/8 and 10X respectively.

4. **Both endpoint deficits.** As S³=S and ‖S‖=1,

       |S_ji| = |⟨Sg_j,S Sg_i⟩| ≤ √(δ_iδ_j).

   For each pair profile use 100[δ_iδ_j−|S_ji|²]≥0. Write
   r=√(p_i p_j), G=⟨g_j,g_i⟩, U=⟨g_j,Bg_i⟩, V=⟨g_j,Cg_i⟩ for
   i in A. The expressions for S_ji are

       G−3r                  j in B, adjacent to i,
       2V−3r                 j in B, nonadjacent,
       2(U+V)−3r             j in A, distinct,
       2(q_B+q_C)−1−3p_i     j=i,    q_B=‖Bg_i‖², q_C=‖Cg_i‖².

   The first line uses V=0 by triangle freedom. The second uses G=0.
   The squared moduli use the full complex products before taking real
   parts. The last line also gives 6p_i≤q_B+q_C≤1−3p_i. Test these
   two inequalities at each degree against 1, t_i and the cap slack.

## Integer certificate

Run from the repository root with Python 3.10 or later.

    python -S search/degree30/audit_rank_two.py
    python -S search/degree30/verify_rank_two.py

The [audit](../search/degree30/audit_rank_two.py) reconstructs the
pair orbits, expands the squares as Gram forms, checks the caps and
expands all products independently. The [verifier](../search/degree30/verify_rank_two.py)
builds the system in the same integer units as the notes. There are
67,014 variables including the constant, 14,036 equalities, 70,121
scalar inequalities and 8,494 PSD blocks. It reads the [integer
certificate](../search/degree30/rank_two.json.gz) and uses [verify.residual](../search/degree30/verify.py)
to test all signs and sizes and to form a linear combination. The
multiplier of each Gram block is RRᵀ for an integer triangular R.
Each weighted Gram trace and inequality is thus nonnegative, and
all weighted equations vanish.

The remaining coefficient errors are bounded as follows. In a group
with ∑|x_i|≤1, charge the maximum absolute coefficient. Elsewhere
charge the individual coefficient magnitude times the indicated bound.

* For a fixed root arrangement (same context or distinct contexts)
  let r be a pair profile's frequency. Its own variable has bound r,
  an edge energy has bound (10/9)r≤2r, and all its other marked
  entries have bound 10r, since every vector before scaling has norm
  at most one. Sum these costs per frequency variable. If this variable
  represents m ordered profiles, it contributes mr to a total of one.
  Thus for each arrangement charge the maximum cost per unit r divided
  by m, rounded up.
* Group the `four` variables `norm` and `product` separately by
  arrangement, retaining the orientation index for `norm`. A squared
  transfer is at most one and t_i t_j/2≤50/81. The distinct labels
  use representatives from disjoint profiles. Similarly group each
  of the edge tables `square`, `half_product`, `edge4`, `edge2`
  and `marked_energy` separately. The marks are |G|², t_i t_j/2,
  |G|⁴, t_i²/2 and t_i t_j|G|²/2, each at most one.
* Group `countmat` by weight and by whether both counts concern
  the same side. Before identifying symmetric entries, the nonnegative
  terms sum to at most 49/64. Each total count is at most seven and
  the weights t_i and 10δ_i each have mean one. Group `swap` by
  arrangement and by norm or mixed product. Each sum of √t_i G_ki
  over a subset of a context has modulus at most √10 by Cauchy,
  and these products are stored divided by ten. Again representatives
  from disjoint classes suffice.
* The remaining `budget` entries are frequencies or deficit averages
  bounded by one. The remaining `d19` and `four` entries have bound
  one by the normalizations in notes 98, 102, 109, 111 and 112. Entries
  of A S² A have modulus at most one since its trace is one. In particular
  the restricted edge Gram entries sum over partners of a root before
  averaging, so Cauchy applies to columns of norm at most one. The two
  neighbour masses in note 112 are at most 70/9, with products divided
  by 64 and mixed projection terms divided by eight. Use the coarse
  bound ten for `moment` and `twice`.

The exact output is

    0 ≤ weighted sum ≤ −10210286066168793389844947708
                        +7431132068837136094374600553
                      = −2779153997331657295470347155 < 0.

This contradiction excludes S³=S and proves the theorem. ∎

The optional numerical generation uses `run_whole.py --involution
--solve --normalize --regularization 1e-7 --certificate FILE.gz`.
The optimizer is unnecessary for either check above. Its approximate
termination status is no part of the proof.

## Two consequences at the central overlap

At Q=20 in dimension 19 the reduced frame sum has spectrum **strictly
inside** (1,2), by the equality discussion of [note 117](117-center.md).
In every dimension the corrected fourth moment satisfies τ(E⁴)<1/8
there. In fact (4) of [note 113](113-fifth-line.md) is now strict
wherever T>0. Its correction for extra dimensions has strictly positive
slack if Δ>0. In dimension 19 equality would require each sign list to
have at most one nonzero entry by the comparison of third and fourth
powers in that proof. This would give rank at most two.

## Short independent check of the global trace inequalities

In the rank-two proof the global spectral cuts of coupled.py,
pencil.spectral, slope_cuts.py and walks.py need only one interval
0 ≤ D ≤ 68749/50000 and three equalities
Q=20, 16(D+2C)=310 and X=9/4.
The [script](../search/degree30/check_rank_two_interval.py) builds all 19 scalar and nine nonzero
matrix tests using the original code with empty local tables.
Each entry is affine in D. Both endpoints pass exact rational checks,
so convexity gives the whole interval. The two d19.py overlap bounds
are immediate at Q=20 and the rootword spectral bounds follow from the
reduced frame eigenvalues 1, 3/2, 2.

Here is a short check of the D interval that bypasses the general
angle bound and its quantitative version. Let S=2E have unit
eigenvectors u,v of eigenvalues 1,−1 and vanish off these two.
For each reduced context projection P let
a_P=‖Pu‖², b_P=‖Pv‖². Then a_P+b_P=1 by the trace of P S².
Also ∑ b_P=1. The identities of note 102 give

    O = 11/16 − D/2 = ∑ ‖(I−P) E P‖²_F
      = (1/2)∑ (a_P b_P + |⟨u,Pv⟩|²).

Let A minimize a among the contexts. Then a_A≤∑ a_P b_P≤2O
and b_B≤1−b_A=a_A for any other B. Consequently

    L_AB = ‖P_A E P_B‖²_F ≤ (√a_A+√b_B)²/4 ≤ 2O.

Theorem 3.48o already gives L_AB>1/1000, hence D<11/8−1/1000.
For the weaker bound actually used in the code, here is a direct
argument requiring only the probability floor p>1/132.

Suppose O≤1/100000. Let m_y be the mass of A-neighbours of y in B,
and r_y=3|1−3m_y|. The sum of S entries at these neighbours with
weights √p is √p_y(1−3m_y), and that at the complement is its
negative. Thus ∑ p_y r_y²≤9L_AB by Cauchy and 4m_y(1−m_y)≤1.
As 1/p≤9+132δ for δ=1−9p, we have ∑_B 1/p_y≤222. It follows
that ∑_B r_y ≤ √(222·18/100000) < 1/5. Every degree into A is 3
or 4. Write H for the set of degree-four events in B. Then

    ∑_B r_y=∑_{i∈A} δ_i |N_B(i) △ H|.

Hence some i₀ sees exactly H. This is unique since two identical
B-neighbourhoods force |(S²)_{ij}|=9√(p_i p_j) by the compression
A S² A=A+4A(BC+CB)A−9Ψ (now using full context projections), contrary
to |(S²)_{ij}|≤√(δ_iδ_j) and δ_i+δ_j<1. So the remaining nine
A events have total deficit below 1/5. Each event in B sees exactly
three of those nine, covering at most 30 of their 36 unordered pairs.

Take a missing pair i,j among the nine. Since ⟨g_i,Bg_j⟩=0,
expansion gives (S²)_{ij}−3√(p_i p_j)=2(BS+SB)_{ij}.
This has magnitude at most 8√L_AB < 1/25. But
3√(p_i p_j)>√(4/5)/3 and |(S²)_{ij}|≤√(δ_iδ_j)<1/10,
a contradiction. This proves D<11/8−1/50000 as required.

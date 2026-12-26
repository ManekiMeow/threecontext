# Uniform probabilities are impossible on thirty events

**Theorem 3.28a.** No three-context GHZ realization on thirty events has
every probability equal to 1/10. This holds in every dimension over ℝ or ℂ,
with arbitrary overlap weights. In particular the entire scalar-defect case
of [Lemma 3.29](08-scalar-defect.md) is excluded.
[Theorem 3.28b](18-weighted-local.md) extends the proof to an explicit
neighbourhood of the uniform distribution.

The proof is analytic. It counts ways in which two events share neighbours
in **both** other contexts. A local squared-norm inequality on two events
restricts such pairs to opposite degree types. A second one on three events
makes the pairs a matching. Counting the same incidences across the three
contexts then forces all overlaps to be flat.

## Setup

Use the actual nonzero overlaps as edges. Rephase unit event vectors so
that each context sums to Ψ = √10 ψ. Thus ‖Ψ‖² = 10 and ⟨x,Ψ⟩ = 1 for every
event x. We use the same symbol for an event and its unit vector. Each
context is orthonormal. The neighbours of any event form an orthonormal
set by triangle freedom.

Fix a context A and order the others B,C. The type of x in A is its two
degrees (d,e) into B,C. If S,T are the sums of its neighbours in B,C, then
S,T,Ψ−S−T are orthogonal with squared norms d,e,10−d−e. Their overlaps
with x are 1,1,−1. Bessel gives

    1/d + 1/e + 1/(10−d−e) ≤ 1.

The types are (3,3), (4,3), (3,4), (2,4), (4,2) and (4,4).
The last three saturate the inequality. In particular

    x = 3S/4 + T/2 − Ψ/4       for (2,4),
    x = 3(S+T)/4 − Ψ/2         for (4,4),

and the incident overlaps are 1/d and 1/e on the respective sides.
By the [saturation consequences of Theorem 3.24](05-uniform-probabilities.md)
the saturated events in A all have the same type. At most one can have
type (4,4). Two of type (2,4) have zero common B-neighbours and two common
C-neighbours, with B,C exchanged for (4,2). These facts also follow by
taking inner products of the displayed formulas with a second saturated
event.

For distinct x,y in A write m = |N_B(x) ∩ N_B(y)| and
n = |N_C(x) ∩ N_C(y)|. We will count

    L_A = ∑_{unordered x,y in A} (m−1)(n−1).

A positive summand requires either m = n = 0 or both m,n ≥ 2.

## 1. Pairs with no common neighbour

These pairs form a matching of type (3,3) events, each with all incident
overlaps 1/3. In fact for such x,y let w_y = y − Ψ/10 and
E = Π_A + Π_B + Π_C − 3I/2 − 3|ψ⟩⟨ψ|/2. Then EΨ = 0 and

    ⟨w_y,E x⟩ = −3/20,    ‖w_y‖² = 9/10,    ‖E x‖² = 1/40

by [Lemma 1.1](01-basic-bounds.md). Equality in Cauchy gives E x = −w_y/6,
uniquely determining y. For a neighbour z of x, triangle freedom and
z ⟂ y give ⟨z,x⟩/2 − 3/20 = ⟨z,E x⟩ = 1/60. Thus ⟨z,x⟩ = 1/3, and the
context sums give the claimed degrees. Substitution also gives

    2 ∑_{z adjacent to x} z = 3x − y + Ψ.                         (1)

If A contains a saturated event h of type (2,4), no such pair x,y exists.
Taking the inner product of h's expansion with x gives 3m + 2n = 3
for the common counts of h,x. Thus x shares one B-neighbour and no
C-neighbour with h, and likewise for y. The three C-neighbourhoods of
h,x,y partition C, of sizes 4,3,3. Let b be the B-neighbour shared by
h and x. All its C-neighbours lie in N_C(y) by triangle freedom. The
inner product with b of (1) for y has left side 2 and right side
0 − 1/3 + 1, impossible. The (4,2) case is symmetric.

## 2. Pairs with m,n ≥ 2 have opposite types and m = n = 2

**Saturated endpoints.** Suppose x has type (2,4). Then N_B(x) ⊆ N_B(y).
Every C-event outside N_C(x) has a neighbour in N_B(x), by taking its
inner product with the expansion of x. Thus N_C(y) ⊆ N_C(x). In that
expansion ⟨y,T⟩ = 1 and ⟨y,x⟩ = 0 force ⟨y,S⟩ = −1/3. Its remaining
at most two B-neighbours must carry sum 4/3. They alone require squared
norm at least 8/9, and the C-neighbours require at least 1/4. These
neighbours are mutually orthogonal, a contradiction.

If x has type (4,4), y is unsaturated. Its m+n shared neighbours have
overlaps with y summing to 2/3 by the expansion of x. The remaining
neighbours of y carry 4/3. Put h = m+n ≥ 4 and k = deg(y) ∈ {6,7}.
If h = k this is impossible. Otherwise Bessel on the two sums and
the residual of Ψ gives

    1 ≥ 4/(9h) + 16/(9(k−h)) + 1/(10−k).

The right side increases with h ≥ 4 and at h = 4 is at least 28/27.

**Two types bounded by (4,3).** Suppose both x,y have degrees at most
four into B and three into C. Let U,D,D′ be the sums of their common,
x-only and y-only B-neighbours. Write V,F,F′ for the analogous C sums.
Let R = Ψ−U−V, d = ‖D‖²+‖D′‖² and e = ‖F‖²+‖F′‖². Consider

    u = 4(x−y) − 3(D−D′) − 4(F−F′),
    v = 100(x+y) − 46U − 58V + 50R − 60(D+D′+F+F′).

Direct expansion gives

    300‖u‖² + ‖v‖² = −7000 − 384m + 864n + 300d + 2400e
                     ≤ −7000 − 384m + 864n + 300(8−2m) + 2400(6−2n)
                     ≤ −40.

Indeed U,V are orthogonal to each other and to all four private sums.
The only possible cross terms between the private sums are D with F′
and D′ with F. They cancel in the displayed combination, as do the
overlaps of x,y with U,V after using the row sums. This excludes the
case, also after interchanging B and C.

**Opposite types.** We are left with x of type (4,3) and y of type (3,4).
If m = 3, then N_B(y) ⊆ N_B(x). Put z = Re⟨y,V⟩. Bessel on y against
the sums of its three B-neighbours, its n common and 4−n private
C-neighbours, and the residual of Ψ gives

    1 ≥ 1/3 + z²/n + (1−z)²/(4−n) + 1/3.

Thus z > 0 since n ≥ 2. Apply Bessel to 3x+y against the two neighbour
sums of x and the residual of Ψ. Their squared norms are 4,3,3 and the
real parts of the overlaps are 4,3+z,−3−z. Hence

    10 ≥ 16/4 + 2(3+z)²/3 > 10.

Exchanging x with y and B with C excludes n = 3. Therefore m = n = 2.

## 3. The opposite pairs form a matching

Suppose i has type (4,3), and j,k both have type (3,4), each sharing
two neighbours on each side with i. Exchanging B,C handles the other
orientation. The following explicit sum of three squared norms rules
out this configuration.

Use the three coordinates i,j,k. Set

    w = (9,8,8),     M = [30  5  5]
                         [ 5 25  0]
                         [ 5  0 25].

To z in B or C assign a real three-vector v_z supported on its neighbours
among i,j,k. Use (a,b) = (21,19) on B and (23,17) on C.
If z misses i, assign b to each incident coordinate. If z meets i and
t of j,k, assign

    X_t = (30a − 5bt)/(30−t)  to i,
    Y_t = b − X_t/5           to each incident coordinate among j,k.

On any incident coordinate ℓ the dot product M_ℓ·v_z is 30a for ℓ = i,
and 25b for ℓ = j,k, where M_ℓ denotes a row of M. Form the vector

    W = −Ψ ⊗ w − ∑_{ℓ=i,j,k} ℓ ⊗ M_ℓ + ∑_{z in B∪C} z ⊗ v_z.

The last sum has squared norm ∑‖v_z‖². Indeed on a B–C edge the two
coefficient vectors have disjoint support, and on a nonedge the event
vectors are orthogonal. Cross terms against the three selected events
use just the constant dot products above and the context sums.

For explicit arithmetic put c_t = X_t²−18X_t + t(Y_t²−16Y_t).
On one side let d,e be the degrees of i and j (also k) and p the
number of neighbours common to all three. Among the d neighbours of i
the counts at t = 0,1,2 are d−4+p, 4−2p, p. The contribution from
this side to the squared norm, including its cross terms, is

    (d−4+p)c_0 + (4−2p)c_1 + p c_2 + 2(e−2)(b²−16b) − 2(30a+50b).

Adding the two sides with triple counts p_B,p_C to
10‖w‖² + ∑_ℓ(‖M_ℓ‖² + 2 w·M_ℓ) gives

    ‖W‖² = −72409/841 + (1117955 p_B + 637143 p_C)/41209
          ≤ −45/49,

since p_B,p_C ≤ 2. This contradiction proves the matching claim.

## 4. Counting across contexts

Let s_A count events of types (2,4) or (4,2), v_A of types (3,4) or
(4,3), and w_A of type (4,4). Put t_AB = |E(A,B)| − 30 and similarly
for the other pairs. Let s_{B→A} count B-events of degree two into A.
By summing the degrees on A,

    t_AB + t_AC = v_A + 2w_A.

For b in B and c in C let h_bc be their number of common A-neighbours.
Then ∑mn = ∑_{b,c} binom(h_bc,2) by double counting, with the left
sum over unordered pairs of A-events. Edges bc have h_bc = 0. For a
nonedge use binom(h,2) = h−1 + (h−1)(h−2)/2, whose last term is
nonnegative even at h = 0. Thus

    ∑mn ≥ ∑_{x in A} deg_B(x) deg_C(x) − (70−t_BC)
         = 90 + 3(t_AB+t_AC) + w_A − s_A − (70−t_BC).

Also ∑m = ∑_{b in B} binom(deg_A(b),2) = 30 + 3t_AB + s_{B→A},
and similarly for ∑n. Combining gives

    L_A = ∑mn − ∑m − ∑n + 45
        ≥ 5 + t_BC + w_A − s_A − s_{B→A} − s_{C→A}.

Summing over the three contexts X gives

    ∑_X L_X ≥ ∑_X (5 + v_X/2 + 2w_X − 2s_X).                    (2)

On the other hand, if s_A = 0, the two matchings in Sections 1 and 3
are on disjoint sets of vertices, so L_A ≤ (10−w_A)/2. If s_A > 0,
Section 1 removes the first matching, and pairs of the s_A saturated
events each contribute −1. Thus L_A ≤ v_A/2 − binom(s_A,2).

Subtracting these upper bounds from the respective summands on the
right of (2) gives v_A/2 + 5w_A/2 when s_A = 0, and at least
5 − 2s_A + binom(s_A,2) ≥ 2 when s_A > 0. The differences sum to at
most zero. Consequently every event has type (3,3) and L_X = 5 for
each X. Every event must therefore be in the first matching and have
all incident overlaps 1/3. Fix a matched pair x,y and a third event z
of their context. Taking the inner product of (1) with z gives 2k/3 = 1,
where k is the number of neighbours common to x and z. This is impossible
for integer k. ∎

## Scope and verification

The theorem excludes uniform probabilities in arbitrary dimension and
all 55 scalar-defect profiles. It does not settle nonuniform (10,10,10).
No support enumeration, SDP solver or catalogue is required. The exact
arithmetic of the two squared-norm contradictions and the count is
reproducible with the [checker](../search/uniform30_local.py).

```sh
python search/uniform30_local.py
```

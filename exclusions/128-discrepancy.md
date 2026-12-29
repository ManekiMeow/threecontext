# A weighted discrepancy test on missing partners

In any positive three-context GHZ realization choose x in A with
probability p. Denote the B,C neighbours by U,V, using any
triangle-free extension. Write u,v for their respective probabilities.
Use the unit event vectors as names for their events, s_y=√p_y,
η_T=∑_{y∈T} s_y y, δ_y=1−9p_y and ε=δ_x. Write A,B,C for the full
projections and S=2(A+B+C)−3I−3ψψ†. We use
Sψ=0, ‖Sy‖²=δ_y and ⟨y,Sh⟩=⟨y,h⟩−3s_y s_h on edges as in
[note 116](116-deficit-floor.md). Everything works over either field,
with no dimension bound.

## One residual, many tests

Set

    W = 2(η_U+η_V) − ψ − 3√p x,      r_y=Re⟨y,W⟩.

The first three terms reflect ψ in the span of the neighbours.
Their sum has norm one and inner product 3√p with x. Thus W⊥x,
‖W‖²=ε. Let J consist of mutually orthogonal events outside B,
each orthogonal to x and to all of V. Two choices are C∖V and the partners other than x
in A sharing no C-neighbour with x. In either case

    ∑_{y∈J} r_y² ≤ D = ε − (v−3p)²/(v−p),                        (1)
    2 Re⟨y,η_U⟩ = s_y + r_y.

Indeed η_V−√p x has squared norm v−p>0, is orthogonal to J and
has inner product v−3p with W. If v=p it would vanish and have
nonzero inner product. For J in A one may remove the far partners
Z (sharing neither a B- nor a C-neighbour) and subtract p(Z) from
D simultaneously, since r_z=−s_z on Z. For J=C∖V one has

    ∑_{y∈J} s_y r_y = 2u+v−1.                                    (2)

Choose H=U (σ=1) or H=B∖U (σ=−1), and let β=∑_{h∈H}δ_h,
M_y=9p(H∩N(y)). For any real weights a_y and ℓ,

    ∑_{y∈J} p_y [3a_y−(2a_y+a_y²−2ℓa_y)M_y]
         ≤ β + 9p(H)ℓ² − 3σ ∑_{y∈J} a_y s_y r_y.                   (3)

To prove this, note 2 Re⟨y,η_H⟩=s_y+σr_y. Summing the edge
formula over its contributing terms gives

    3 ∑_{h∈H∩N(y)} s_h Re⟨y,Sh⟩ = s_y(3/2−M_y)+(3/2)σ r_y.

Now sum the nonnegative squared norms ‖Sh−3s_h f_h‖² over H, with

    f_h=∑_{y∈J∩N(h)} a_y s_y y − ℓψ.

Use Sψ=0 in the cross term. This gives (3) directly. One can strengthen
it by choosing the optimal offset ℓ_h=∑_{y∈J∩N(h)} a_y p_y separately
for each h, subtracting 9∑_H p_h(ℓ_h−ℓ)² from the right side.

## A bound using just two incidence classes

Set a_y=2/5 when |H∩N(y)|≤1 and −3/10 otherwise, and ℓ=−3/50.
In the first class M_y≤1, in the second M_y≥2−β. Consequently the
bracket on the left of (3) is at least .192 in the first class and
.192−.546β in the second. All decimals here are exact.

For example, let R be the mass of partners in A missing a common
C-neighbour with x after removing the far partners, and R₂ the mass
among those seeing at least two members of H. By (1),(3),

    .192 R − .546 β R₂ ≤ β + .0324 p(H)
               + 3√[(.16 R − .07 R₂)(D−p(Z))].                    (4)

This applies to both H choices at every root, without a degree or
cardinality assumption. It retains the reverse deficits, the one-sided
missing mass, the far mass and the root sector slack in one inequality.

## Consequences at a rigid event

If ε=0, every y in either choice of J sees a **nonrigid** event
of U and a **nonrigid** event of B∖U. Indeed the overlap with each
of their state sums is s_y/2. On any contact with a rigid h one
has s_h⟨y,h⟩=s_y/3 by the edge formula. No integer multiple gives
the required half. If y itself is rigid it meets mass exactly 1/6
in each part by the same edge formula, so has at least two contacts
in each. This also applies with B and C exchanged.

Thus a single rigid event, in any context of any size, forces
**at least four neighbours and seven non-neighbours in each other
context**. Indeed u=v=1/3 by (1), so C∖V is nonempty and the parts
of B of mass 1/3 and 2/3 both contain nonrigid events. Each even
contains at least two, since its total deficit is a positive integer
and individual deficits are strictly less than one.

## A uniform quantitative extension

**Theorem 3.2b.** In contexts of any sizes, an event x satisfies

* ε>1/2000 if x has at most three neighbours in B,
* ε>1/2500 if x has at most six non-neighbours in B. This improves
  to ε>1/2000 if also v≥1/3.

In particular ε>1/2500 if |B|=10 with no size restriction on A or C.
If |B|=|C|=10 then ε>1/2000, equivalently p<1999/18000. Indeed,
unless one degree is at most three, both sides have at most six
non-neighbours and v≥1/3 follows from the probability cap. This
improves the uniform gap in [note 116](116-deficit-floor.md) by
a factor of five.

Suppose ε≤1/2000. From (1) with either side in the role of V,

    (v−1/3)² ≤ ε [2/9 + (v−1/3)/3].

Thus |v−1/3|<.011, and similarly for u. As all probabilities
are at most 1/9, U contains at least three events and B∖U at least
six. Under the first hypothesis take H=U, so n=|H|=3. Under the
second take H=B∖U, so n=6. In both cases β=σ(3−9u) and
9p(H)=n−β. For n=6 and v<1/3 we only seek a contradiction under
the stronger assumption ε≤1/2500.

Use J=C∖V and set w=v−1/3, ν=1−v, z=∑_{y∈J}s_y r_y.
Equation (2) gives β=(9/2)σ(w−z). The weighted mean ā of a_y
with weights p_y/ν lies in [−.3,.4], and the variance is at most .35².
Therefore

    |∑ a_y s_y r_y − ā z| ≤ .35 √(ν D − z²).                      (5)

This is Cauchy after projecting off the vector (s_y) in (1). The
average lower bound on the left bracket of (3) and ā are the same
convex combination of the two class values. Substituting (5) in (3)
thus gives, for at least one of the pairs (k,d)=(0,1.2),(.546,−.9),

    .192ν−.0036 n ≤ C₀ β − σ d z + 1.05 √(ν D − z²),
    C₀=.9964+kν.

Substitute β and apply Cauchy once more to obtain

    L = .192ν−.0036 n − (9/2)σ C₀ w
      ≤ √{ν D [((9/2)C₀+d)²+1.05²]}.                             (6)

For fixed w, D is at most

    [e(2/9+w/3)−w²]/(2/9+w+e/9),

where e=1/2500 for n=6 and w<0 and e=1/2000 otherwise. Indeed
substitution in (1) gives this ratio at e=ε, increasing in e.
For clarity we give details of the small final scalar comparison.
Here L>.03 by |w|<.011. Put

    F(w) = L²(2/9+w+e/9)
          − ν [((9/2)C₀+d)²+1.05²] [e(2/9+w/3)−w²].

Equation (6) requires F≤0. Expand F=∑ c_i t^i at t=w−w₀ with the following shifts.

| Situation | w₀ if k=0 | w₀ if k=.546 |
|---|---:|---:|
| n=3 | .0045 | .006 |
| n=6, w≥0 | 0 | 0 |
| n=6, w<0 | −.0039 | −.00525 |

In all six polynomials direct expansion gives

    c₀>.00002,     c₂>25,     |c₃|<18,     c₄≥0,     degree≤4.

Also |c₁|<.004 unless n=6 and w≥0, where c₁>0 and t≥0. Since
|t|<.017 we get
F>.00002−.004|t|+24t²>0. This contradiction proves the claim. ∎

The [optional checker](../search/degree30/check_half_discrepancy.py)
verifies the constants and all six polynomial expansions with rationals.

[Positive controls](../search/degree30/audit_half_discrepancy.py)
test (1)–(3) with the two weights above on H33 and its 51-event
refinement, as well as equality checks on the real parts of a formal
complex Gram. The latter is not a positive-semidefinite control.

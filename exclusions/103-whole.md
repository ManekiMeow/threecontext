# One averaged system allowing every degree

This numerical research tool for (10,10,10) assembles the
[low-pattern budgets](97-global-moments.md), [weighted overlap
constraints](98-frame-cuts.md), [joint fourth and fifth
moments](102-coupled-angles.md) and additional counting identities.
It imposes no symmetry of the graph or probabilities. **No exclusion
follows from building the system or from a small numerical shift.**
A feasible point may mix different types of graphs without any
single graph realizing those moments.

## Reproduction

From the repository root, build a model with the standard library.
Add `--solve` for the optional numerical calculation, which requires
NumPy, SciPy and Clarabel with the faer backend. These are large
single-threaded problems. Allow several GB of memory and potentially
hours for the solve.

    python search/degree30/run_whole.py --no-angles
    python search/degree30/run_whole.py --dimension19
    python search/degree30/run_whole.py --paired
    python search/degree30/run_whole.py --paired --dimension19 --classes

The first line uses the degree, deficit and projection moments with
all low patterns. The second includes the angle and dimension-19
bounds. The third includes the angle bounds valid in every dimension
and distinguishes middle events with exactly two reverse contacts.
The last includes both refinements plus the larger class matrices.

The optional solver minimizes a common additive shift of the inequalities
and the PSD diagonals as in `generate_projections.py`. Numerical elimination
may retain only a subset of the equations. Save the raw iterate, dual
and retained equation indices via `--iterate FILE.npz`. The output is
diagnostic even if the optimizer reports success. Use `--certificate
FILE.gz` to save a **strictly** separating dual if the integer check
succeeds, and `--verify FILE.gz` with the same model switches to replay
it. This uses the conservative absolute bound 10 on every variable in
`verify.py`. Cell-vector and projection products are scaled by ten
and their vectors have norms at most one. A split sum has at most
seven terms of magnitude at most 10/9. The other auxiliary bounds
are in the linked notes.

## Which graphs are covered

Start with any positive realization and extend its nonorthogonality
graph to a maximal triangle-free graph between the same contexts.
A new edge can carry zero overlap. All pair Gram formulas keep that
possibility. Maximality means each cross-context nonedge has a common
neighbour in the third context. For two roots in A a private neighbour
of the first in B exists exactly when a private neighbour of the second
in C exists. Indeed a private B vertex must share a C neighbour with
the second root, and the first cannot see that C vertex. The converse
uses the same argument. The neighbourhoods of two distinct A events
cannot coincide on either side by [Proposition 3.14](04-support-structure.md).

The degree domain and pair tests in `whole.py` use the following results.

* Every degree is positive, at most [seven](67-no-eight.md), and the
  two sum to at most [nine](34-strict-total.md). Opposite a singleton
  there are at least [five](52-leaf-four.md). Its unique partner
  has [two or three](86-four-shape.md) contacts back, and by maximality
  its other degree is the complement of the singleton's other degree.
  If there are three reverse contacts, use [note 89](89-three-five.md).
  The remaining rows in the singleton's context have both degrees in
  [three through five](92-leaf-caps.md).
* By [notes 71](71-unique-seven.md), [74](74-seven-singleton.md) and
  [88](88-converging.md), at most one event is a singleton or has degree
  seven. The two neighbours of a (2,7) event on the short side have
  [exactly two contacts](53-nested-seven.md) towards the long side.
* The [two-row](33-two-hall.md), [three-row](35-three-hall.md) and
  [middle](32-middle-hall.md) expansion bounds apply to common neighbours
  as well as to the roots. If m common neighbours must fit their
  neighbourhoods inside u unused positions in the other context, then
  u ≥ m + 1 for 2 ≤ m ≤ 7, and u ≥ 1 for m=1.
  At most ∑_{j≥3} binom(u,j) can have degree at least three there,
  by distinctness. Each remaining one costs deficit at least 1/15,
  or 16/25 if u=1. Summed over the 45 unordered root pairs the
  required low contacts cannot exceed the sum of binom(k,2) over
  middle vertices with k neighbours back and at most two on the
  opposite side.
* Comparable neighbourhoods towards B force the sum of the two
  probabilities below 8/45 by [Proposition 3.92](13-pair-reduction.md).
  For an A event i let V be the mass of its A partners lacking a
  common neighbour with it in either context. For each such j,
  ⟨g_j,E g_i⟩ = −(3/2)√(p_i p_j). Since E g_i is perpendicular
  to the state, Cauchy with the centred sum of these partners gives
  9p_i V² ≤ (1−9p_i)V(1−V). Thus V ≤ 1−9p_i. At most five unordered
  pairs in each context have neither kind of witness (Proposition 3.93a).
* The count bounds are from [note 97](97-global-moments.md),
  the [28-edge floor](72-disjoint-four.md) and
  [Theorem 3.22e](96-subcubic-independent.md). In `marginals.counts`
  these are also imposed conditional on the first degree, weighted by
  1 or by 10p_i. Summing degrees at either end of a pair of contexts
  counts the same edges even with that conditioning.

## Middle events and paths

The [projection model](25-projected-pairs.md) double counts a path
i–z–j using both the edge i–z and the pair i,j. `marginals.capacity`
uses a cumulative version of this argument. For i in A and z in B,
if j is another A event, z has at most 10−|N_C(i)∪N_C(j)| contacts
in C. If j is in C, z has at most 10−d_A(j) contacts in A. In the
edge enumeration the multiplicity is d_A(z)−1 or d_C(z), respectively.
For each threshold subtract the paths whose upper bound does not
exceed the threshold from the paths whose actual degree is at most
the threshold. The remainder is a nonnegative collection. Apply the
usual probability, projection and edge Gram inequalities to its sums.

With `--paired`, if z,w are the **only** neighbours of i in a context,
then i is unique for this pair and its opposite degree equals
10−|N_C(z)∪N_C(w)| by maximality. Thus this slice of the common cell
can also be counted on the directed i–z edges retaining z's degrees
and i's opposite degree. Moreover Π_B f_i is the sum of its projections
onto z and w. Pairing this identity with f_i and each of the two
projections gives the three linear equalities in `marginals.anchor`.
Each other common contact of z,w has a neighbourhood comparable to
that of i. On this slice the sum of the two scaled masses is at most
16/9. Off this slice apply the ordinary 10/9 cap to each common contact.

Finally `marginals.rectangles` counts i,j,z,w in two orders. The
first root i sees z,w. The second root j sees one or both. Keep
the degree class of i towards w, and record the count, the masses
of i,z,w and the two weighted overlaps on i–z and i–w. First fix
i,j and multiply each cell contribution by the number of choices in
the other cell, excluding coincidences. Next fix z,w and use the split
common cell for i, multiplying by the cell count for j, again excluding
coincidences. The sampling divisors for the second root are nine or
ten according as the two roots are in the same or different contexts.
Here we use the three choices where at least one of the opposite
pairs i,j and z,w lies in a single context.

## Degree-weighted neighbourhoods in three contexts

These necessary conditions use all the mixed profiles of a (10,10,10)
realization. They hold for complex rays as well as real rays and on any
triangle-free extension of the support. No assumption on dimension,
uniformity, or symmetry of the graph is needed. The exchangeable tests
average the choice of names A,B,C and use a uniformly sampled first
event in A.

Write [x,y] for the real part of the inner product. Use the
state-weighted events f_i with context sums ψ. Let N_X(i) be the sum of
f_j over neighbours j in X, d_X(i) their number, and P_X the orthogonal
projection onto the span of X.

### Seven equalities per degree pair

Fix i in A and put B_i=N_B(i), C_i=N_C(i), Q_i=P_C f_i. For any vector Z,

    ∑_{j in X} [Z,N_Y(j)] = ∑_{z in Y} d_X(z) [Z,f_z].           (1)

Use the following six choices, keeping the ordered degrees of i fixed
throughout the average.

| X | Y | Z |
|---|---|---|
| A | B | C_i or Q_i |
| B | A | B_i, C_i or Q_i |
| B | C | B_i |

These include degree-weighted reflected contributions because
2Q_i−f_i is the reflection of f_i in C. For the seventh identity take

    ∑_{y in B} [B_i,P_C f_y] = [B_i,ψ].                            (2)

The proof of (1) is to switch the sums. Equation (2) uses P_C ψ=ψ.
In the first line the j=i summand vanishes by triangle freedom.
In the second line the z=i summand is d_B(i)[Z,f_i] and must be
included. Each sum over the other nine members of A uses nine times
the average for a distinct pair. Sums over B and C use ten times
the relevant cross-context average. In the last line the profile for
i and z in C is read with the two degree coordinates of i reversed.
Each term is an entry or a linear combination of entries already
available in the two-root tables.

### Coupled contractions

For a source event in A or B, read its degrees towards the other of
these contexts and then C. For a source in C, read its degrees towards
A then B. Use any class functions on ordered degree pairs. For example
the five classes can be low in both directions, low only in the first
or only in the second, degree (3,3), and all other pairs. Here low
means degree at most two.

For each source context X and class h define

    F_Xh = ∑_{i in X,h} f_i,       S_Xh = ∑_{i in X,h} ψ.

For X=A,B also form, with Y the other of A,B,

    U_Xh = ∑_{i in X,h} N_Y(i),    V_Xh = ∑_{i in X,h} N_C(i),
    Q_Xh = P_C F_Xh.

The joint real Gram of all these vectors is positive semidefinite.
In particular any linear combination of the reflected class sums
2Q_Xh−F_Xh has the same norm as the unreflected combination. One can
bound its inner product with an arbitrary combination of the other
vectors by Cauchy–Schwarz. This test couples both directions of A–B
reflection to both neighbourhood sums and the actual class sums in C.

Every entry is available. For two roots both outside C use their
projections to C already in the profile. For a root in C its test
vectors lie in C, so P_C on the other side can be dropped. Same-context
pairs include the diagonal once. Since the solver stores ten times
the real inner products, the multipliers giving the ordinary Gram
are 1 on the diagonal, 9 on the distinct same-context contribution,
and 10 on the cross-context contribution.

The implementation takes signed sums and differences of the A and B
vectors. For C use the classes interchanged by reversing the two degrees
in their corresponding signed combinations. Fixed classes contribute
only to sums. Some redundant vectors are omitted. Each test is a Gram
test in its own right, independently of any rank or independence.
This adds two blocks of orders 25 and 29, with no auxiliary variables.

### Checks and interpretation

The exact diagnostic compares (1)–(2) and the displayed Gram entries
with direct vector calculations in an indefinite Hermitian sample and
a variation with four contacts removed, covering all five degree
classes. These test the coefficient identities only. Indefinite
examples cannot be positive controls for semidefiniteness.

Run the two coefficient checks with

    python search/degree30/audit_fan.py
    python search/degree30/audit_rectangles.py

The second recomputes 216 rectangle equalities from the complex
fixture with the full reverse degree before merging degree classes.

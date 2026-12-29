# Reflected flows and the exclusion of subcubic pairs

## One side cubic forces a four-cycle

**Proposition 3.22d (computer-assisted).** Let A and B be two ten-event
contexts with positive probabilities in a three-context GHZ realization.
If every event in B has exactly three neighbours in A, then the actual
A–B support contains a four-cycle. The other context can have any size.
This holds over ℝ or ℂ in every dimension.

Assume that there is no four-cycle. Each A-event has degree d ≤ 4 since
its d neighbours in B cover 2d distinct other events of A. Write P_d for
the number of A-events of degree d. There is at most one leaf, by
Proposition 3.83. Since the total degree on A is 30, the multiplicities are

    (P_1,P_2,P_3,P_4) = (l,i,10−2i−3l,i+2l),    l = 0 or 1.

The cubic case i=l=0 is already impossible by the
[reflected pair theorem](14-pair-reflection.md). We give exact conic
certificates excluding the other nine choices. These use only local counts.

## Reflected flows in both directions

For an ordered choice of sides X,Y from A,B use the reflection
F=Y†(2Π_C−I)X, with columns indexed by X. The letters X,Y here also
denote the matrices of rephased unit vectors. Use probabilities p_x and
weights w_x=9p_x, so the weights sum to 9 per side and are at most 1.
For x in X and y in Y put

    g_xy = Re F_yx √(p_y/p_x).

By reflection and the context sums, for every x,

    ∑_y g_xy = 1,        ∑_{y∼x} g_xy = −1.

The flux w_x g_xy is unchanged when we reverse the two sides. Also, for
every subset S of Y, contraction of F gives

    ∑_{x in X} w_x (∑_{y in S} g_xy)² ≤ ∑_{y in S} w_y.           (1)

We use (1) with singletons and with the neighbourhood of each event in X.
We match the two directions of each flux using length-three paths.

## Profiles and column shapes

Call an A-event's degree d its label. A B-event's label t is the sorted
triple of degrees of its neighbours in A. Fix a root x in X. Group the
events of X as follows, omitting empty groups.

* Group 0 is the root alone. When X=A, group the others by degree and
  by whether they share a neighbour with the root. Exactly 2d share.
* When X=B, put the 12−∑t nonsharing events in one group. For every
  degree e make a group of the (e−1) t_e events sharing via an A-event
  of degree e, where t_e is the multiplicity of e in t.

A profile consists of the root label and group sizes m_i. A column y in Y
has shape c with c_i neighbours in group i. In particular c_0 indicates
adjacency to the root. Each c_i is between 0 and m_i. The label of y is
determined by the shape. The following restrictions are used.

* For X=A a column has size three. One incident with the root can
  contain no nonsharing event.
* For X=B an incident column of degree d must have d in t and contains
  d−1 other events from the group sharing via degree d. A nonincident
  column uses at most t_e events from each sharing group e. Indeed, two
  of them sharing via the same A-event would give a four-cycle.

For each pair (a,b) in A×B the profile and shape determine the signature
σ_e counting degree-e neighbours of b other than a that share a neighbour
in B with a. For X=A this is read directly from the sharing groups.
For X=B on an incidence the signature is t_e−[e=d]. Off the incidences,
it is the number of neighbours of a in b's group sharing via degree e:
each gives one path b–a′–b′–a, and a′ determines b′ uniquely by the
absence of four-cycles.

## The necessary inequalities

For each profile let n be the sum of w_x over its roots x. For each
column shape c at this profile let u_c,z_c,e_c be the sums of
w_x, w_x g_xy, w_x g_xy² respectively over the ordered pairs (x,y) of
that profile and shape. For each group i sum
w_x (∑_{y∼v} g_xy)² over profile roots x and group members v, obtaining
E_i. All variables are local to the indicated direction and profile.

The shape counts satisfy

    ∑ u_c = 10n,        ∑ c_i u_c = d_i m_i n,
    ∑ c_0 c_i u_c = m_i n           for sharing groups,
    ∑ c_i(c_j−[i=j]) u_c ≤ m_i(m_j−[i=j]) n.

Here d_i is the degree in group i. The last line counts ordered pairs
and uses the absence of four-cycles. For X=B the counts u_c of columns
of each degree d sum to P_d n.

The n sum to 9 per side. The n for degree d in A sum to at most P_d,
improved to 9P_1/25 at d=1 (Proposition 3.83) and 14P_2/15 at d=2
(the one-neighbourhood bound p ≤ α(1−α)/(1+3α) at α≤2/9).
For X=B, ∑ t_d n ≤ d P_d by counting all incidences of degree d.
The fluxes satisfy

    ∑ z_c = n,       ∑ c_0 z_c = −n.

For each (d,t,c_0,σ) the sums of z_c in the two directions coincide.

Finally, by Cauchy–Schwarz the following matrices are positive semidefinite:

    [ u_c  z_c ]           [ m_i n       ∑ c_i z_c ]
    [ z_c  e_c ],          [ ∑ c_i z_c   E_i       ].

For each label in Y, the sum of e_c for columns of that label is at
most the total n of that label in the reverse direction, by (1).
The sum of E_i over groups of degree d and all profiles is at most

* ∑_{roots in B} w_b t_d for X=A, or
* ∑_{roots in A} w_a d_a for X=B (only d=3 occurs).

These are (1) summed over all degree-d neighbourhoods, counting each
member of Y with its multiplicity. Both right sides use n from the
reverse direction.

## Verification

Run [`python search/reflected_shapes.py`](../search/reflected_shapes.py) with NumPy, SciPy and Clarabel. No incidence matrices
are generated. Each two-by-two PSD condition with entries (a,b;b,c)
is represented by the Lorentz-cone vector (a+c,a−c,2b). Clarabel
proposes dual weights for the equalities, inequalities and cones.
The checker rounds to integers and adjusts the signs and cone coordinates
to make the resulting linear combination nonnegative. It then verifies
using only integers that the constant coefficient plus 100 times the
sum of all absolute nonconstant coefficients is strictly negative.

Indeed all variables have absolute value ≤100. The counts are at most 90,
the energies at most 36 by (1), and the fluxes obey z_c² ≤ u_c e_c.
Each verified contradiction is therefore valid even with rounding errors. ∎

## The leaf cases and the full subcubic exclusion

**Theorem 3.22e (computer-assisted).** Between any two ten-event contexts
of positive probability some event has at least **four** neighbours
in the other. The third context has arbitrary size. This holds over
ℝ or ℂ in every dimension.

The leafless case is [Proposition 3.22c](24-reflected-profiles.md). Suppose a subcubic pair has a leaf. Write
D=30−|E|, with E the set of its edges. On either side there are ℓ=0
or 1 leaves by Proposition 3.83(d), giving the degree counts
```
(P₁,P₂,P₃) = (ℓ, D−2ℓ, 10−D+ℓ).
```
On a side with a leaf, D≥2. Each leaf has deficit 1−9p at least
16/25, and each degree-two vertex at least 1/15. Since all ten
deficits sum to one, D≤7. We give twelve integer certificates,
one for each D=2,…,7 and each leaf pattern (0,1) and (1,1).

Use the same reflected fluxes and two-by-two positive semidefinite
conditions as for the one-sided cubic exclusion. The following
changes allow four-cycles.

* Label each vertex x by its degree d and
  h(x)=∑_{y∼x}(3−deg(y)). Include its side in the label for (0,1).
  For (1,1) average the two orientations.
* Keep the root x as group 0. Group the other vertices on its side
  by degree fᵢ and number sᵢ of neighbours shared with x. As in the
  four-cycle proof there are no identical neighbourhoods, so
  sᵢ≤min(2,d,fᵢ), with sᵢ<d if fᵢ=d. If mᵢ is the group size then
  ∑_{i>0} mᵢsᵢ=2d−h(x), by counting two-step paths. Use every such
  profile for which h(x) is attainable by a choice of d opposite degrees.
* An opposite column y of shape c has degree e=∑ cᵢ and
  h(y)=∑ cᵢ(3−fᵢ), with f₀=d. If c₀=1 no non-root group with sᵢ=0
  can occur. If c₀=0 no group with sᵢ=fᵢ can occur. The signature
  used to match the two directions of each flux is now the number
  of simple paths of length three from x to y,
  ∑_{i>0} cᵢ(sᵢ−c₀). Indeed we choose the penultimate vertex in
  group i and then a common neighbour with x other than y.

For clarity, let Qₑ count degree-e vertices on the opposite side.
For a root profile of weight n and shape weights u_c impose
```
∑_{c of degree e} u_c = Qₑ n,   ∑ c₀(3−e) u_c = h(x)n,
∑ cᵢ u_c = fᵢmᵢ n,             ∑ c₀cᵢ u_c = sᵢmᵢ n   (i>0 in the last sum).
```
The second sum uses the degree e of each shape. Drop the bound
on pairs that used absence of four-cycles. The n sum to nine and
the degree-wise caps on n are as before. On each side the total
weighted number of incidences into opposite degree e is
∑ c₀u_c over all its profiles and shapes of that degree, at most
e Qₑ. This same quantity bounds the sum of the group energies Eᵢ
of degree e in the reverse orientation by (1). The individual
energies e_c are bounded in sum by opposite label weight, as before.

Run [`python search/reflected_leaves.py`](../search/reflected_leaves.py) with NumPy, SciPy and Clarabel.
The checker verifies all twelve conic separations using the same
integer arithmetic and variable bound of 100. No support graphs
are generated. ∎

## One side cubic forces a degree of at least five

**Theorem 3.22g (computer-assisted).** In two positive ten-event contexts A,B, if all ten
B-events have degree three towards A, at least one A-event has degree
at least five towards B. The third context may have arbitrary size.

Suppose all degrees on A are at most four. The possible multiplicities
are the same nine noncubic profiles as before, and it remains to exclude
a positive number R of four-cycles. No two events on the same side
have identical neighbourhoods, by the argument in the
[degree-two-or-three exclusion](24-reflected-profiles.md). Hence two
events of degrees d,e share at most

    M(d,e) = min(d,e)−[d=e]

neighbours. In particular two B-events share at most two neighbours, so

    1 ≤ R ≤ floor(∑_d P_d binom(d,2)/2).

Indeed ∑_d P_d binom(d,2) counts unordered pairs in B with multiplicity
equal to their intersection size, and each cycle uses one pair of
multiplicity two.

### Refined profiles

Use the previous fluxes, labels, weights and two-by-two energy inequalities.
Replace the sharing groups and signatures as follows. In either direction
group 0 is the root alone. Write m_i for the size of group i, d_i for its
degree and s_i for the number of neighbours its members share with the root
when i≠0. The number of four-cycles through the root is
r=∑_{i≠0} m_i binom(s_i,2).

* For an A-root of degree d, group the other nine by degree e and
  intersection s, with 0≤s≤M(d,e). Use every distribution of the
  available degrees with ∑_{i≠0} m_i s_i=2d. The columns have size
  three. A column through the root cannot use a group with s=0,
  and a column missing the root cannot use a group with s=e.
* For a B-root label its three neighbours 1,2,3 in order of degree
  t_1≤t_2≤t_3. Group the other nine B-events by the subset S of these
  three that they meet. Only proper subsets occur. The three pair
  counts h_{ij} range from 0 to M(t_i,t_j)−1, since i,j already
  share the root. Hence h_{i}=t_i−1−∑_{j≠i} h_{ij}, and the empty
  group takes the remainder. Require nonnegative counts. It suffices
  to retain one choice up to relabelling equal-degree neighbours.
  The multiset of (t_i,t_j,h_{ij}) determines that choice. With
  exactly two equal degrees only a swap of the two corresponding
  pairs is possible, and with three equal degrees all six pair
  permutations are induced by point permutations.

A column through the B-root is one of its three neighbours i, so it
uses the root and *every* member of each group S containing i. Other
columns use non-root groups with their available multiplicities.

For a pair (a,b) in A×B use the full signature

    multiset of (deg(v), |N_B(a) ∩ N_B(v)|) over v in N_A(b) ∖ {a}.

At an A-root these are just the group data. At a B-root the intersection
with neighbour i for a nonincident column is ∑_{S containing i} c_S,
where c is the column shape. For the incident column j≠i it is
1+h_{ij}. Enforce the bound M in either case. As before match the two
directions of the flux by both endpoint labels, incidence and signature.

### Counts and consistency

At each root profile use both the weights w_x and the marked weights
1−w_x. The marked weights sum to one on each side. Each set of column
counts uses its own weights throughout. The ten-column total, degree
sums and prescribed opposite degree counts are unchanged. The number
of incidences of group i≠0 with the root in one column, summed over
columns, is now m_i s_i. Adding back the marks recovers ordinary counts:
impose the degree multiplicities on A, the d P_d incidences of A-degree
d in all B-labels, and equality of the column counts in both directions
by both labels, incidence and signature. Also impose symmetry of ordered
pairs by degrees and intersection size on each side, and equality of
the two sums of r, each equal to 2R within the displayed bounds.

For the cases with a leaf or P_2≥4 use the elementary bound
∑_c c_i(c_j−[i=j]) u_c ≤ m_i(m_j−[i=j]) M(d_i,d_j)n for non-root
groups in the unmarked counts. In the other three cases refine these
counts for both sets of weights, as follows.

For groups i,j other than the root, count ordered pairs of distinct
members with intersection l. Use one variable for both orders when
the groups differ and count both orders within a single group. Necessarily

    max(0,s_i+s_j−d_root) ≤ l ≤ M(d_i,d_j).

The lower bound counts their overlap within the root neighbourhood.
The sum of these variables over l equals m_i(m_j−[i=j]) times the root
count. The sum weighted by l equals the column sum on the left of the
preceding bound. Including pairs involving the root in both orders,
the sum weighted by binom(l,2) equals 2R per root. Enforce the bounds
on 2R and the following identities.

* Summing this last expression with marked root weights gives 2R again,
  equal to the sum of r over all roots with marks added back. The same
  rule for each ordered pair type (degrees and intersection) gives its
  ordinary count by rooting at its first member.
* With marks added back, counts of ordered triples by their degrees and
  three intersection sizes are unchanged by exchanging the first two
  vertices.

Run [`python search/reflected_one_side.py`](../search/reflected_one_side.py) with Clarabel, NumPy and SciPy.
The checker imports the same integer dual verification as the previous
proof. The extra pair variables store one tenth of the counts, hence
are bounded by 9·9·8/10<100. All nine systems give strictly negative
upper bounds for a nonnegative linear combination. ∎

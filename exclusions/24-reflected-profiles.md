# A reflected pair with no four-cycle

**Proposition 3.22b (computer-assisted).** Suppose two positive ten-event contexts
A and B have an actual nonorthogonality graph of minimum degree at least two
and maximum degree at most three. Then this bipartite graph contains a
four-cycle. The third context has arbitrary size, and the proof works over
ℝ or ℂ in any dimension.

The [cubic theorem](14-pair-reflection.md) already eliminates the regular
case. The new cases include pairs with 24 through 28 edges and no leaves.
We use linear inequalities on local counts. They require neither a catalogue
of graphs nor enumeration of incidence matrices.

## 1. A family of inequalities for a pair

Write H for the incidence matrix, p,q for the probabilities in A,B, and
s,t for their positive square roots. The [reflection](14-pair-reflection.md)
F is a contraction with Ft=s, F†s=t. It agrees with the negative of the
overlap matrix on incidences. With hⱼ the j-th column of H, put
gⱼ = diag(s)F eⱼ/tⱼ. Then
```
1ᵀgⱼ=1,   hⱼᵀgⱼ=−1,   ∑ qⱼ gⱼ=p,   ∑_{j adjacent to i} qⱼ (gⱼ)ᵢ=−pᵢ,
∑ qⱼ gⱼ gⱼ† ≤ diag(p).
```

Let P=I−J/10, L=2P+P HHᵀP. The last inequality gives
∑ qⱼ gⱼ† L gⱼ ≤ ∑ pᵢ Lᵢᵢ. For a real a, a real column vector z on B
and a real vector ρ on A, expand
```
0 ≤ ‖√2 P gⱼ + P(Hz+ρ)/√2‖² + ‖HᵀP gⱼ + a eⱼ−z‖² .
```
Hence
```
gⱼ† L gⱼ ≥ −2 Re⟨gⱼ,P(a hⱼ+ρ)⟩ − ‖a eⱼ−z‖² − ‖P(Hz+ρ)‖²/2.      (1)
```

Let xᵢ=3−deg(i) on either side. Both sides have D=30−|E(H)| vertices
of degree two. Write h(i) for the number of degree-two neighbours of i.
Then
```
Lᵢᵢ = 2.7 + 0.4 deg(i) + 0.2 h(i) − 0.05 D .
```
Use both orientations of H, always averaging their sums. Take
ρᵢ=(b+c Hᵢⱼ)xᵢ with the same b,c at every root j in both orientations.
The four linear identities for gⱼ allow us to replace the first term on the
right of (1) **in the probability-weighted sum over both orientations** by
```
2a(1+deg(j)/10) + (bD+c h(j))/5 + 2(c−b)xⱼ .                    (2)
```
Indeed the term −2 Re⟨gⱼ,ρ⟩ summed with qⱼ contributes
2(c−b)∑ pᵢ xᵢ, which accounts for the last term after reversing sides.
The parameters a,z may vary with j. If b=c=0 this replacement holds
separately at each root.

## 2. Local counts assuming there is no four-cycle

Any two vertices on one side share zero or one neighbours. Root one side
at j. Write x=xⱼ, h=h(j), d=3−x and k=2d−h. Exactly k other vertices
on the root side share a neighbour with the root. Let f count the degree-two
vertices among the remaining 9−k. The type (x,h,f) therefore fixes all
group sizes on this side:
```
group                     degree three      degree two
root                                  one vertex of degree d
disjoint from root          9−k−f                 f
sharing with root           k−(D−x−f)             D−x−f .
```
Omit empty groups. A vertex on the other side is described by its counts
m=(m₀,m₁,…) of neighbours in these groups. Here m₀ refers to the root,
r=∑ mᵢ is two or three and s is the number of its degree-two neighbours.
No disjoint group can occur together with the root.

For (1) choose z constant on each group. Up to the factor 1/2, the last cost
is determined by the local counts, since
```
‖P(Hz+ρ)‖² = ∑_{opposite vertices} [m·z+(3−r)(b+c m₀)]²
               − [∑ᵢ sizeᵢ degᵢ zᵢ + bD + c h]²/10 .
```
This gives a linear expression in the number of occurrences of each m.

## 3. The necessary linear system

Each root j is counted twice, with weights 9qⱼ (unmarked) and 1−9qⱼ
(marked), using its own side's probabilities. All variables are nonnegative.
For each type and mark use a root count n, and a count for each column
shape m, summed over these weighted roots. Average the two orientations.
Also use a variable V for each unmarked type, summing 9qⱼ gⱼ† L gⱼ.
The reflection inequality implies
```
∑ V − ∑_{unmarked} n(2.7+0.4d+0.2h−0.05D) ≤ 0.                 (3)
```
Impose lower bounds on V from (1)–(2) with b=c=0, and on ∑V with
common b,c. It suffices to find any finite collection making (3) impossible.

The remaining constraints in the checker are elementary counts.

* Root counts total ten, the marked counts total one, and summing x and h
  over all roots gives D and 2D. Degree-two roots have marked weight at
  least 1/15. Indeed their opposite neighbourhood has mass at most 2/9.
  The three-sector bound of Theorem 3.17 gives qⱼ ≤ (2/9)(7/9)/(1+2/3)=14/135.
* Write H₂ for the number of edges between two degree-two vertices.
  Then ∑ xh=H₂, and at every root ∑_{columns}(3−r)s=H₂.
  For 0<D<10 we have H₂<2D by connectivity. In fact two components would
  give two independent vectors in the intersection of the two context spans
  by Proposition 3.82(a). Theorem 3.53(b) bounds this dimension by two,
  and Proposition 3.61 excludes equality.
* For each type and mark, there are ten columns per root, D small columns
  and h incident small columns. The incidences into a group add to its size
  times its degree. Each member of a sharing group occurs once with the
  root. For groups i,l the column sum of mᵢ(mₗ−[i=l]) cannot exceed
  sizeᵢ(sizeₗ−[i=l]), because no pair repeats.
* With marks added back, each fixed column of type (r,s) occurs at ten
  roots, is incident at r of them, and is incident at s degree-two roots.
  Averaging both orientations, the number of occurrences of these columns
  is ten times the number of roots with (x,h)=(3−r,s).
* Count ordered pairs and triples of distinct vertices on the root side
  by the degrees and by the zero-or-one intersection on each pair.
  Swapping the first two vertices preserves the corresponding counts after
  permuting labels. For triples with second and third vertices in groups
  i,l, their intersection is one on exactly ∑ mᵢ(mₗ−[i=l]) ordered pairs.
  Subtract from sizeᵢ(sizeₗ−[i=l]) to count intersection zero.

## 4. Exact verification

Run [`python search/reflected_profiles.py`](../search/reflected_profiles.py) with NumPy and SciPy.
For D=2,3 the checker separates the possible values of H₂. For
D=1,4,…,9 it uses only the connectivity bound. For D=10 it sets H₂=20.
All eighteen linear systems give a strictly positive lower bound in (3).
Together with the cubic exclusion for D=0 this proves the proposition.

The floating optimizers only propose tests and multipliers. Each proposed
a,b,c,z is rounded to a multiple of 10⁻⁶ **before** forming (1)–(2) in
integer arithmetic. After the solve, the checker rounds multipliers to
multiples of 10⁻⁹ and enforces the correct signs. For nonnegative variables
v with E v=f and A v≤g and objective ℓ·v, every y and every z≤0 give
```
ℓ·v ≥ f·y + g·z + 150 min(0, minᵢ (ℓ−Eᵀy−Aᵀz)ᵢ).
```
This uses ∑ vᵢ≤150: the counts total 10 and 100 respectively, while
∑ V ≤ tr L ≤ 39 by 9qⱼ≤1, contraction and
tr L = 18 + ∑ⱼ (deg(j)−deg(j)²/10).
The final positive lower bounds are verified with integers alone. ∎

## 5. Pairs containing four-cycles

**Proposition 3.22c (computer-assisted).** In any three-context GHZ realization with
two ten-event contexts of positive probability, at least one of the twenty
degrees between them is one or at least four. The third context may have
arbitrary size. This holds in every dimension over ℝ or ℂ.

It remains to consider a pair containing a four-cycle, with D=30−|E(H)|
at least one by the cubic exclusion. No two vertices on one side have
identical neighbourhoods. In fact equality would prevent both ordered
three-paths through the other two contexts, so the two probabilities would
sum to at most 1/9 by Proposition 3.72(b). All eight other events on that
side would then be rigid, contradicting Theorem 3.1 since the opposite
side has size ten. Thus any two rows share at most two columns, and
two degree-two rows share at most one. In particular D=10 is impossible
here.

### Coupling the two orientations

Use the notation of (1). Give each vertex i the label ℓ(i)=(xᵢ,h(i)).
For each label choose real numbers b(ℓ), c(ℓ) and for each e=0,1 choose
a skew-symmetric real matrix Tₑ on labels. At a root j set
```
ρᵢ = b(ℓ(i)) + Hᵢⱼ c(ℓ(i)) + T_{Hᵢⱼ}(ℓ(j),ℓ(i)).
```
The weighted real fluxes qⱼ Re(gⱼ)ᵢ are invariant under reversal,
because the reflection F is replaced by F†. Thus the skew terms in
−2 Re⟨gⱼ,ρ⟩ cancel upon probability-weighted summation and averaging
the orientations. The other terms use the two weighted sums of gⱼ as
before. Consequently we may use the following lower bound on
gⱼ† L gⱼ **in the averaged sum**:
```
2a(1+d/10) + 2(c(ℓ(j))−b(ℓ(j))) + ∑ᵢ ρᵢ/5
    − ‖a eⱼ−z‖² − ‖Hz+ρ+τ1‖²/2 .
```
Here d=deg(j), and τ is arbitrary since adding any constant vector
gives a norm at least that of the centred vector. As before a,z and
now τ may vary by root type. The bound also holds at individual roots
when b,c,T vanish. All quantities are linear in the local counts for
fixed test parameters, as the label of an opposite vertex is read off
from its column.

### Counting repeated intersections

Write R for the number of four-cycles. A root j belongs to r of them,
one per other vertex sharing two columns with j. Thus the numbers of
non-root vertices sharing two, one or zero columns with j are
```
r,   k=2d−h(j)−2r,   9−k−r.
```
Split each group by degree as before and record its size in the root
type. Every vertex of a group sharing g columns occurs with the root
g times. In particular, if its degree equals g it never occurs without
the root.

For groups i,l excluding the root, put N=sizeᵢ(sizeₗ−[i=l]) and
M=∑ mᵢ(mₗ−[i=l]) summed over columns. Add a nonnegative variable B for
the ordered pairs in these groups sharing two columns, with the same
root weighting as the column counts. Use one variable for the two
orders of distinct groups, and count both orders within a single group.
Set B=0 if both groups have degree two. Then
```
N−M+B,   M−2B,   B
```
are the nonnegative counts of ordered pairs sharing s=0,1,2 columns.
Here N is multiplied by the corresponding root count when aggregating.
Each count vanishes if the groups share gᵢ,gₗ columns with the root
and gᵢ+gₗ>d+s. As before we count ordered pairs and triples by degree and
intersection size, imposing invariance under swapping the first two
vertices.

The following consistency checks use only double counting.

* At each root, 2r plus the sum of B over all **ordered** pairs of
  groups is 2R. We either fix R or impose a lower bound. The sum of
  this expression over marked roots equals the sum of r over all
  roots with marks combined. Both are 2R, since marked weights sum to
  one on each side.
* The same marked-root rule counts all ordered pairs of vertices by
  degrees and intersection size. Include pairs involving the root in
  both orders, as well as pairs among the remaining nine. The result
  equals the count obtained by rooting each pair at its first vertex
  with marks combined.
* Each opposite vertex with a fixed label is seen ten times over all
  roots and once over marked roots. By averaging orientations those
  counts are ten and one times the total number of roots with that
  label. The counts of cells classified by both endpoint labels and
  incidence are invariant under exchanging the labels.

### Verification

Run [`python search/reflected_cycles.py`](../search/reflected_cycles.py). For D=1 separate R=1 from R≥2.
For D=2,…,9 use just R≥1. All ten systems certify a strictly positive
lower bound on the same reflection objective (3). The integer dual
check uses a mass bound of 900 in place of 150. The additional B
variables total at most 10·9·8=720, since they count a subset of the
ordered pairs among the nine non-root vertices at each root. This
proves the extension. ∎

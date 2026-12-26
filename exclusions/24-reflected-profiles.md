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

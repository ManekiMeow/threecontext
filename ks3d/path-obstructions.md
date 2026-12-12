# Obstructions from paths of length three

We require distinct projective rays. An embedding of a graph may include extra perpendicular
pairs, so every exclusion here is valid for ordinary subgraphs. Vertex numbers for the examples
are zero-based in the graph6 strings of [the 17-graph list](mugs.json).

## The product identity

**Lemma 9.1.** Put $p_{ij}=|\langle v_i,v_j\rangle|^2$ for unit representatives in dimension
three. For any simple path $a-b-c-d$ in the perpendicularity graph,

$$
p_{ad}=(1-p_{ac})(1-p_{bd})>0.
$$

Indeed, complete $b,c$ to a basis $b,c,w$. Only the $w$ components can contribute to
$\langle a,d\rangle$. Both are nonzero since $a\ne c$ and $b\ne d$ as rays. This also proves
the usual exclusion of four-cycles.

**Proposition 9.2 (a graph test over both fields).** For every nonedge $ij$ use a formal variable
$s_{ij}=s_{ji}$, and write $s_{ij}=0$ on edges. For each pair of three-edge paths with the same
endpoints form the row

$$
(a-b-c-d)-(a-e-f-d)\quad\longmapsto\quad
s_{ac}+s_{bd}-s_{af}-s_{ed}.
$$

If a sum of rows has all coefficients nonnegative and a positive coefficient on any pair
joined by a three-edge path, the graph cannot embed even in complex dimension three.

*Proof.* Substitute $s_{ij}=-\log(1-p_{ij})$. These numbers are finite and nonnegative. By
Lemma 9.1 every row vanishes and every endpoint pair of a three-edge path has strictly positive
$s$. The proposed sum would be positive. Equivalently, multiply the identities and cancel
positive factors. A product of factors at most one with a strictly smaller factor cannot be one.

This only uses counts of paths and their diagonals. In particular it works when the graph
specifies just part of the orthogonality data. A linear program can propose row multiplicities.
The [verifier](check_structure.py) rechecks the signed counts with integers. Failure to find a
certificate leaves the graph undecided.

For example, on the cubic ten-vertex graph (second in the list), use the three differences

* $(1,6,0,7)-(1,8,4,7)$,
* $(3,9,2,7)-(3,6,0,7)$,
* $(5,8,4,7)-(5,9,2,7)$.

The sum reduces to $s_{01}+s_{23}+s_{45}$. The three paths $(0,7,4,1)$, $(2,7,0,3)$ and
$(4,7,2,5)$ make every term strictly positive. This graph passed both Born matrix relaxations in §7.

## Exact separation of the two fields on the 17 examples

**Proposition 9.3.** Number the graphs 1 to 17 in file order. Proposition 9.2 excludes
1, 2, 4, 5, 6, 9, 11, 12, 13, 14, 16 and 17. Graph 7 is excluded by a basis identity.
Graphs **3, 8, 10 and 15** each admit a faithful embedding over $\mathbb C$ but none over
$\mathbb R$. Thus the entire list has an exact treatment. The list itself and its use for
blocking are prior work. For independent machine-checked real obstructions on the larger
blocking database see [Siddique and Mian](https://arxiv.org/abs/2607.26413).

**Graph 7.** Vertices 8, 9, 10 form a basis. For each $j$ of these three there is a path
$0-b-c-1$ with $b,c,j$ a basis. The pairs $(b,c)$ are $(2,3),(6,4),(7,5)$. With
$P_j$ the projector onto ray $j$, the unsquared identity is
$\langle0,1\rangle=\langle0,P_j1\rangle$. Summing gives $3\langle0,1\rangle=\langle0,1\rangle$,
contradicting Lemma 9.1. The same proof applies to any graph containing this pattern.

### Real obstruction for graphs 3 and 10

Use the following named vertices.

| graph | poles $P,Q$ | $A,B$ perpendicular to $P$ | $C,D$ perpendicular to $Q$ | $U,V$ | $z$ |
|---|---|---|---|---|---|
| 3 | 2, 3 | 4, 6 | 5, 7 | 8, 9 | 10 |
| 10 | 6, 9 | 2, 3 | 4, 5 | 7, 8 | 10 |

In each case $z$ is the common normal to $P,Q$, $A\perp C$, $B\perp D$,
$U\perp A,D$ and $V\perp B,C$. Use unit horizontal directions $h,k$ perpendicular to $P,Q$
respectively in $z^\perp$. Choose signs so $\langle h,k\rangle=d\ge0$. If $d=0$ then
$h=Q$ and $k=P$ as rays. Orthogonality of $A,C$ forces one to be horizontal, a coincidence.
Thus $0<d<1$.

No member of the four can equal $z$, and a horizontal one would force its partner to equal $z$.
Scale them as

$$
A=h+a z,\quad B=h+b z,\qquad C=k-(d/a)z,\quad D=k-(d/b)z .
$$

The horizontal projections of $U,V$ are parallel. In fact their ratios of $k$-component
to $h$-component (inner products with $k,h$) are both $-d/(ab)$. For graph 3 the common
perpendicular of $z,U$ must then equal that of $z,V$, identifying 1 and 0. For graph 10 the
common normal to $U,V$ is horizontal and hence perpendicular to $z$. This forces edge
$11,10$ despite path $11,0,1,10$, contradicting Lemma 9.1. The two ratios involve complex
conjugates over $\mathbb C$, which is precisely where this real proof uses the field.

### Real obstruction for graph 8

Here $P,Q=10,11$ and $A,B,C,D=2,5,4,3$. Complete $P,Q$ by their common normal $z$ and use
the same horizontal directions as before. Again $d=0$ is impossible. A vertical $A$ would
make $C$ horizontal and its orthogonal mate in $Q^\perp$ vertical, coinciding with $A$.
The same applies to the other three, so the preceding parametrization holds.

The mates of $A,B,C,D$ are $6,9,7,8$. Ray 0 is orthogonal to the mates of $A,D$ and ray 1
to those of $B,C$. Each has nonzero vertical component, as $h,k$ span the horizontal plane.
Scale that component to one. The pairs of inner products with $h,k$ are then
$(1/a,-b/d)$ and $(1/b,-a/d)$. Inverting the two-by-two Gram matrix of $h,k$, the equation
$0\perp1$ becomes

$$
1/(ab)+ab/d^2+3-d^2=0.
$$

Positive $ab$ is impossible. For negative $ab$ the first two terms sum to at most $-2/d$,
and $2-d(3-d^2)=(1-d)^2(2+d)>0$. This also rules out negative $ab$.

### Real obstruction for graph 15

Take $z=1$. The three horizontal rays $0,8,9$ each have a pair of orthogonal mates in
their perpendicular plane. One mate in each pair is perpendicular to 10 and the other to 11.
Both 10 and 11 have nonzero $z$ component by Lemma 9.1, so write them as $z+r,z+s$, with
$r,s$ horizontal. For each of the three distinct horizontal unit directions $h$ perpendicular
to $0,8,9$ respectively, the projections into $\operatorname{span}(z,h)$ are orthogonal. Thus

$$
\|h\|^2+(r\cdot h)(s\cdot h)=0.
$$

A homogeneous binary quadratic vanishing on three different projective directions vanishes
identically. Taking a nonzero horizontal $h$ perpendicular to $r$ gives a contradiction.

### Checks and uses

The [exact constructions](check_structure.py) for graphs 3, 10 and 15 use Gaussian rationals.
Graph 8 uses $\mathbb Q(\sqrt{-91})$. The code verifies every edge, nonedge and ray distinction,
with no floating-point tolerance. These four graphs may be used as real forbidden subgraphs.
For a complex search the other 13 are valid obstructions. The product test can also act
directly on larger graphs and does not require the presence of a known small forbidden pattern.

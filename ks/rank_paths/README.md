# Can the rank-two bound force a colouring?

**Disproved on both routes by real bases.** The [dimension-64 construction](../four64/README.md)
has no contacting transversal. In [dimension 192](../four64/route_b.md)
all transversals miss the same basis. The true moments have real
vertex path rank at most one. The earlier attempts below explain
why recovering a quantum model from the formal table is itself difficult.

The previous [shared path conjecture](../shared/README.md)
failed on both routes. Here we retain all its conditions, including
every pair of incomplete-clique remainders. For four disjoint covers
of size $d$ take $\tau(I)=d$, $\tau(P_x)=1$ and write $p_{xy}=\tau(P_xP_y)$.
Add the following two requirements at all vertices, including
orthogonal pairs of endpoints.
$$
 \tau(P_xP_yP_xP_z)=p_{xy}p_{xz},\qquad
 \operatorname{rank}_{\mathbb R}
 \big[\tau(P_x W_i P_z W_j)\big]_{i,j}\le 2 ,
 \qquad W_i\in\{I\}\cup\{P_y\}.
$$
The [full conditions](../shared/unital.md#the-implication-being-tested)
are necessary for a realization by complex rays, since the path
vectors at endpoints $x,z$ are complex numbers
$\langle x|W_i|z\rangle$ with their real inner product.

**Original question.** Does every graph admitting such a table have four
mutually contacting vertices meeting every orthogonality clique of
size $d$? This would treat lack of a transversal (Route A) and
failure to meet all internal bases (Route B) together.

## What fails in reconstruction

These are counterexamples to possible intermediate statements.
**All four graphs are colourable.** They illustrate why proving the
existence of a colouring by first reconstructing the moment table
is difficult.

| Cover size | Maximum real vertex path rank | What goes wrong |
|---:|---:|---|
| [6](twist.md) | 1 | Locally consistent signs give a negative squared norm for a sum of ordered products. |
| [8](phase_examples.md#a-smaller-example-explained-by-a-mixture) | 2 | Two real frames with identical pair probabilities have a mean which no single complex ray model realizes. |
| [9](phase_examples.md) | 2 | Nine incompatible angles exclude even a mixture of complex ray models. |
| [22](biplane.md) | 1 | No complex bases realize the exact positive support, even with other nonzero weights. Even the full joint Gram test passes, but no common-rank projection model reproduces the given moments. |

## Which old counterexamples can survive?

* [Uniform triangles](angles.md). Keeping the first three orders of
  either asymptotic counterexample is impossible, even with arbitrary
  fourth moments. The two planar descriptions of the same squares
  force an integer divisibility condition that fails in both families.
  A separate signed-sum check excludes keeping the varying triangle
  data of the two stored finite witnesses.
* [Cycling three covers](cycle.md). On the six sixth-power graphs,
  a positive table cannot be invariant under even one three-cycle of
  the covers. All nonzero probabilities may vary. There are also
  consequences for the unital family. One cannot impose this
  symmetry by averaging under a rank constraint.
* [Reconstructing rays](phase_gluing.md). Choose an orientation for
  each local plane. A finite system of sign equations checks whether
  the complex square products can be made consistent. For the six
  sixth-power graphs and the signed unital graphs with positive
  contacts this suffices for reconstruction. The [fifth-order
  obstruction](../multiplier_fifth.md) therefore excludes these
  consistently oriented positive tables at 1801.
* [Parity](omissions_paths.md). Under an odd-incidence parity proof
  every vertex must be absent from at least eight of the listed
  bases. At least thirteen bases are necessary. At [thirteen](parity13_paths.md)
  at least $d$ vertices must occur five times. With positive
  probabilities on every allowed contact, at least seven labels
  carry singletons. These facts already hold without the new rank
  and repeat requirements.

Run the exact checks from the repository root with Python 3 and NumPy.

~~~sh
sh ks/rank_paths/check.sh
~~~

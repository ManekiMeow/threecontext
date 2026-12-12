# A graph reduction using all six pairs of colours

Take the full orthogonality graph of a real ray set, with a specified family
of required bases. Proper 4-colourings are available for free. Rotate an
orthonormal frame generically so that no coordinate vanishes, and use the four
octants modulo antipodes. Two rays in one colour have representatives with
positive inner product. The following test works even for proper 4-colourings
that are unrelated to coordinates.

**Proposition 24.1.** For **every** proper 4-colouring of a KS graph, each of
the six unordered pairs of colours $i,j$ has an odd path of this form.

* The path starts at the colour $i$ vertex of a required triangle missing
  $j$, and ends at the colour $j$ vertex of a required triangle missing $i$.
* Its vertices alternate colours $i,j$. Every even-numbered edge belongs
  to a required triangle, numbering the edges from one.

The six paths are automatically edge-disjoint. Paths for complementary pairs
are vertex-disjoint. This applies also to the minimal family of §19.

*Proof.* Seek a transversal using just $i,j$. Each required triangle has
one or two available vertices. A single vertex is forced. For every
$i,j$ edge draw an arrow from $i$ to $j$, adding the reverse arrow if it
belongs to a required triangle. Interpret a one at an $i$ vertex as
selection and a one at a $j$ vertex as omission. Every arrow imposes
monotonicity, and the reverse arrows make exactly one end selected.
The forced $i$ vertices are sources of ones, the forced $j$ vertices
demand zeros. If none of the latter is reached, assigning one precisely
on the reachable vertices gives an independent transversal. Otherwise
a shortest directed path has the stated form. The disjointness follows
from the colours of the ends of each edge.

For example the [fixed integer check](check_quadrant_paths.py) uses the
orthogonal frame $(9,5,29),(6152,-2159,-1537),(58,203,-53)$ on the stored
31 rays. The six shortest paths have lengths $1,1,9,9,7,5$. Thus direct
edges cover only two of the six colour pairs in this frame.

### A counting and recolouring consequence

Let $b$ be the number of required triangles and $b_i$ the number missing
colour $i$. They sum to $b$. Each $b_i$ is positive. Within colours $i,j$,
exactly $b-b_i-b_j$ edges admit reverse traversal, since an orthogonal
pair is in at most one triangle. For the six shortest lengths $\ell_{ij}$
the necessary conditions include

$$
\sum_{i<j}\ell_{ij}\le |E|,\qquad
\frac{\ell_{ij}-1}{2}\le b-b_i-b_j .
$$

A stronger use requires no path lengths. One may interchange $i,j$
on **any collection of connected components** of their induced subgraph.
For a component $C$ let $f_i(C)$ count required triangles whose only
eligible vertex is in $C$ of colour $i$, and likewise for $j$. The smallest
possible number of triangles missing $j$ after these interchanges is

$$
\sum_C\min(f_i(C),f_j(C)).
$$

Indeed a triangle using both colours retains both, and every singleton
changes colour precisely when its component is exchanged. The minimum
must be positive. In a proper colouring globally minimizing the smallest
missing count, with $j$ attaining that minimum, $f_i(C)\le f_j(C)$ for
every $i\ne j$ and every such component. Otherwise exchanging just $C$
would lower the minimum. The directed test is stronger than the component
test because some edges can be traversed only one way.

## Conjectural route to the unrestricted real bound

Here is a sufficient statement with no noncolourability assumption. It
asks for a **witness colouring** and is deliberately stronger than merely
asking for an independent transversal.

**Conjecture 24.2.** Let at most 30 distinct real rays span a graph of
minimum degree at least three, with a family of bases covering all rays.
Suppose that $h_x\ge5$ at every vertex for this family and each of its
bases has a mixed required basis in each of the three coordinate planes
as in Lemma 19.2. There is a proper 4-colouring with some colour pair
having no path of Proposition 24.1.

The conjecture would imply the lower bound of 31. Otherwise take a
vertex-minimal counterexample and minimize the required family. Degree
at most two is extendible, and §19 supplies the remaining hypotheses.
Proposition 24.1 then contradicts the conjecture. The converse is not
needed. A colourable example defeating the stronger statement would
be a reason to refine it.

One tractable first case is a centre with five survivors and at most
two required bases through it. Section 23 requires the product equations
to connect all five, while §20 charges the positive angular gaps without
a direct edge to additional rays. A useful next test is to separate
the paths that must use these extra rays from paths entirely within
the survivor union. The former have a limited budget, and the latter
give algebraic constraints on the survivor angles alone. The six-pair
test also permits changing a colouring one component at a time without
assuming every new colouring arises from rotating an orthogonal frame.

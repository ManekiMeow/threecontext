# Connectivity or a half-turn pair

For a real centre $x$, take one vertex per surviving basis. Join two bases
when a pair of their occurrences can be endpoints of a chain in
[§21](quadrant-implications.md) for some generic quadrant, with opposite
signs. Take the union over quadrants. A direct orthogonality also counts
when the endpoints are eligible with opposite signs. Call the resulting
graph $G_x$. All edges must satisfy [the angular product equation](angular-products.md).

**Theorem 23.1.** If $h_x=5$ in a real KS set, either $G_x$ is connected
or two survivors are rotations of one another by $\pi$ about $x$. In the
latter case at least three bases through $x$ are required, and at least
three classes each contain at least three of the fifteen occurrences.
Thus if $m_x\le2$, four different basis pairs must give angular product
equations connecting all five bases.

The family can again be inclusion-minimal. A weaker graph retaining extra
edges can be used to prove an exclusion by disconnection, provided the
half-turn alternative is also ruled out.

## Proof

Rotate four quadrants together in the horizontal plane. Each survivor
misses exactly one quadrant. Colour its vertex in $G_x$ by the missed
quadrant. Consider any two opposite quadrants $Q,-Q$.

Some connected component must contain **both** missing colours $Q,-Q$.
Otherwise in each component either every survivor hits $Q$ or every
survivor hits $-Q$. Choose the corresponding common sign separately in
each component and one eligible representative per survivor. Failure to
extend would link two chosen representatives of opposite signs, by §21.
They belong to the same component, contradicting the choice. The same
argument applies to the other pair of opposite quadrants.

In particular all four colours occur on nonisolated vertices in every
rotation. If there is an isolated vertex, the other four survivors hit
each generic quadrant a total of three times. By the rotation argument
in [§12](rooted-bases.md) they are four quarter-turns of a single basis.
This includes a half-turn pair.

If the graph is disconnected with no isolated vertex its component sizes
are three and two. A component of size three cannot accommodate both
opposite colour pairs. Therefore in **every** rotation the two vertices
of the smaller component miss opposite quadrants.

This determines their projections. In one survivor the three directions
are distinct modulo a quarter-turn. As the four quadrants rotate through
one of them, that occurrence moves into the previously empty quadrant
and leaves its previous quadrant empty. Thus the missing colour changes
at exactly those three instants per quarter-turn. The second survivor
must change simultaneously by the same step two quadrants away. Hence
its three directions are precisely the negatives of the first three.
The three height products determine the positive heights uniquely, giving
the claimed half-turn.

Opposite directions in a single class require at least three occurrences by
[the multiplicity table](frame.md). The three distinct classes of the pair
therefore force three bases through $x$. This completes the proof.

## An additional cost for the two-vertex component

Fix a member $v$ of one of these two bases and its half-turn $v'$. There is
an open interval of orientations in which these are their sole eligible
members. Their component must obstruct this choice throughout the interval.
Indeed the three-vertex component cannot contain their two missing colours
as it must already contain the other two. Thus it can be given a common
sign for the current choice. The only possible obstruction is a chain
linking $v$ to $v'$.

No internal pair of a shortest such chain contains a survivor occurrence.
If it belongs to a different component, one of the two ends of the pair
can be reached from $v$ and the other from $v'$ by contraposition.
The corresponding partial chain to the occurrence links the components.
Within the two-vertex component the only eligible members are $v,v'$,
which are absent from internal pairs by shortening.

It follows that each of the three heights in the half-turn pair is at
most one. A height above one precludes the chain by the product bound.
For a height below one, the chain must use a pair of two extra rays. If
there is just one such internal pair, its height is 1 on each member,
since its two contacts are to opposite copies on the same line.

## Fixed check

[check_quadrant_paths.py](check_quadrant_paths.py) sweeps all 31 choices of
centre of the stored integer example. It uses integer dot products with
the boundary and its angular derivative to pick each open orientation cell
exactly, including simultaneous crossings. At each cell it independently
checks the forced path of §21 and one exact squared product of §22 from
choosing a positive representative whenever possible.

The 606 cells have the following shortest forced paths, counting directed arcs.

| length | 1 | 3 | 5 | 7 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| cells | 234 | 130 | 154 | 68 | 10 | 10 |

This verifies the mechanism on a fixed example. It is not a classification
of orthogonality graphs.

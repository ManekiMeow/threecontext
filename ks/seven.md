# A ray with two four-element supports in dimension seven

The [local Gram obstruction](double4.md) now excludes the necessary pair
of supports proved below, completing the exclusion of dimension seven.

**Proposition.** Suppose four covering bases of a KS set have dimension
seven. Some ray has support of size four in **two** of the other covers.
Moreover, no mixed basis has shape $3+3+1$.

Use [Theorem 5.10a](../RESULTS.md) for the lower bound of four on each
support size. The only possible shapes of a blocking basis are $331$,
$322$, $3211$ and $2221$, where the digits give the sizes of its nonempty
pieces in the covering bases. "Sees" means has nonzero inner product with.
All numbered results below refer to [RESULTS](../RESULTS.md).

## The two shapes using three covers

**Shape 331 is impossible.** The two three-pieces in covers $A,B$ give a
zero $3\times3$ block. The complementary $4\times4$ block has rank one,
since the three rows of the first piece give three orthogonal vectors
on those four columns, and the columns of the transition are orthonormal.
No row or column of this complementary block vanishes by the minimum
support bound. Thus it has no zero entries. The singleton sees precisely
the complementary four rays in each of $A,B$. Proposition 5.25 gives a
colouring through the singleton, using these two covers as the endpoints
of the two Hall transports.

**Shape 322 implies the conclusion.** Write the three-piece in $A$, the
pairs in $B,C$, and call the last cover $D$. Let $f,g$ be the pair in
$B$. Both see precisely the complementary four rays of $A$. Unless one
already has a second four-element support, both see all five complementary
rays of $C$.

In this last case every contained basis containing $f$ also contains $g$.
Otherwise expansion of $g$ in it would use only rays of $D$ orthogonal to
$f$, of which there are at most three. This contradicts the support of
$g$ in $D$. Here the equality of the two supports in $A$ and in $C$
ensures all the other terms vanish. The same implication holds with
$f,g$ exchanged.

Rotate $f,g$ within their plane, choosing a new ray $w$ orthogonal to
one of their four common neighbours in $A$. The new support on $A$ is
two or three. Indeed no ray of another cover lies in this plane, since
its support in the original $B$ would be at most two. This also keeps
the rotated cover disjoint from the other three.

There is a colouring **through this particular $w$** in the rotated
union. For support two use the [two-coordinate proof](six_dense.md).
For support three use [the short-chain proof](support3/README.md).
In dimension seven the first twenty checks in that proof already
suffice, since there are at most fourteen rays in the other two supports
combined. The proof for a fixed root uses the support lower bound only
between the three unchanged covers. In particular no assumption is needed
on the other rows in the rotated cover.

The selected rays in $A,C$ see both $f,g$, and the selected ray in $D$
sees at least one of them since it sees $w$. Choose that one in place of
$w$. Every old basis containing either of the pair contains both.
Every old basis containing neither is still present in the rotated union.
The resulting selection therefore colours the original union, a contradiction.

## Intersections among the remaining blockers

Suppose no ray has two four-element supports. Only $3211$ and $2221$
remain. Each ray has at most three zeros per other part, with at most
one part attaining three.

Take two distinct intersecting blockers. They have shared rays in at least
two parts. Otherwise the two sets of rays outside their sole shared part
are disjoint and have at least eight members in total, all orthogonal to
a shared ray, whereas it has at most $3+2+2=7$ zeros outside that part.

Thus the union in each part has at most three rays, by using a shared
ray in another part. If two part unions have size three then every shared
ray must belong to one of these two parts, since otherwise it has two
four-element supports. Three such unions are impossible. With exactly
two, the other parts must each consist of disjoint singleton pieces.
Thus both blockers have shape $3211$, and their union has ten rays.
Removing the common four rays leaves two bases of the same three-space.
The two pairs of disjoint singletons give zeros in different rows and
columns of their transition. The two rows can overlap in at most one
position, hence have disjoint support by orthogonality. One must have a
single nonzero, contradicting removal of all common rays.

Consequently the union has at most nine rays. It has at least nine,
since distinct bases cannot share six rays. The union sizes are $3222$.
Removing the five common rays now gives a two-dimensional transition
without a zero, so the two sets of exchanged rays use disjoint parts.
In each part the smaller piece is therefore contained in the larger.
Two $2221$ blockers could then exchange at most one ray each. Two $3211$
blockers have their triple in the same part and could likewise exchange
at most one. Hence intersecting blockers have opposite shapes and share
five rays.

## Finishing the argument

Work with the retained blockers of Proposition 5.27. Their intersection
graph is a matching with possible isolated vertices. Two neighbours of a
single blocker would share at least three of its rays yet have the same
shape. Three components would supply three mutually disjoint bases,
which Proposition 5.27 discards. Corollary 5.28 requires at least four
blockers, leaving exactly two intersecting pairs.

Let $P,Q$ project onto the spans of their respective five-ray intersections.
Then $\operatorname{tr}(PQ)\ge 5+5-7=3$. This is a sum of 25 squared
overlaps, so some pair has modulus at least $\sqrt{3/25}>1/3$. Its rays
are distinct since the components are disjoint, and belong to different
covers by nonorthogonality. Lemma 5.9 extends the pair to a transversal
that already hits all four blockers. This contradiction proves the claim.

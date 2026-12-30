# A path of four crossings forces four doubles

Use the notation of the [two-edge proof](twoedges.md). Suppose the
contact graph on four crossings is a path. Then all crossings
carry just one label on each side, so the [angle bounds](pure.md)
apply. In particular every edge has modulus strictly greater than
$\sqrt{5/8-2(7/13)^2}$ and at least one has modulus greater than
$\sqrt{5/24}$.

To see this, suppose some crossing $z$ is perpendicular to $E$.
Project the other three crossings onto $z^\perp$ and let $C$ have
the resulting columns. On $z^\perp$ the compression of $Z-I$ is
$CC^*-I$. The [two-dimensional image bound](crossings.md) gives
a nonnegative subspace of dimension at least two for this form,
namely the image of $PE$. Hence $C^*C-I$ must have at least two
nonnegative eigenvalues.

Let $H$ be the original Gram matrix of the other three crossings
minus identity and let $v$ be the column of their overlaps with $z$.
Then $C^*C-I=H-vv^*$. The remaining graph is a two-edge path or
an edge and an isolated vertex. Either way $H$ has one positive,
one negative and one zero eigenvalue. Any nonnegative subspace
of dimension two for $H$ contains its kernel, by intersecting
with the orthogonal complement of its positive eigenspace.

But $v$ has nonzero inner product with the kernel. If $z$ is an
endpoint of the original path, the kernel is supported on both
remaining endpoints and $z$ contacts just one of them. Otherwise
the kernel is the isolated coordinate, which contacts $z$. Thus
$H-vv^*$ cannot be nonnegative on such a subspace, a contradiction.
The same reasoning applies to $F$.

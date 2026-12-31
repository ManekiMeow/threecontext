# A sharp bound when a far pair covers one context

[Direct far-pair proof](FAR_COVER.md) · [Exact real example](control_far_split.py)

**Theorem.** Suppose $x,y$ in one context $A$ have combined probability
$p\ge1/9$, share no neighbors in $B$ or $C$ and together cover $B$.
Then they miss at least seven events in $C$. If $A$ is a ten, they miss
**at least eight**, and eight can be attained. Use any positive three-context
GHZ realization over either field and any triangle-free extension.

The [covered-side identity](FAR_COVER.md#a-covered-side) gives $p=1/9$
and the missed events in $C$ have total mass $2/3$.

## Seven in general

Six misses would all have probability $1/9$. By the
[rigid event identities](../../exclusions/01-basic-bounds.md),
each has actual neighbors of total mass $1/3$ in $A$, and each
pair shares actual neighbors of total mass $1/12$. For each $a\in A$,
let $m_a$ be its number of nonzero overlaps with these six. Thus
$$
 \sum_a p_a m_a=2,\qquad
 \sum_a p_a m_a^2=2+2\binom62/12=9/2.
$$
Since $(m-2)(m-3)\ge6\,\mathbf1_{\{m=0\}}$ on nonnegative integers,
the mass with $m_a=0$ is at most $(9/2-10+6)/6=1/12$. But it includes
$x,y$, of combined mass $1/9$.

## Eight for a ten

The other eight events in $A$ must all have probability $1/9$.
Every missed $c$ in $C$ is orthogonal to $x,y$. The remaining eight
events each contribute either zero or $p_c/3$ to the product of the
weighted vector $f_c$ with the state, by the rigid event identities.
Thus $c$ sees three of them by nonzero overlaps. For any two of those
three, the shared neighbor mass is $1/12$, so $p_c\le1/12$.
There must be at least eight missed events to account for $2/3$.

## Sharpness

Use two mutually orthogonal copies of the [real H33 realization](../../RESULTS.md)
with state $(\psi,\psi)/\sqrt2$. For a unit ray $g$, either keep
$(g,g)/\sqrt2$ or split it into $(g,0)$ and $(0,g)$. This preserves
orthonormality in each context and the state expansion. All contacts
project to old contacts. Between split rays only equal copy labels
can have nonzero overlap.

Choose a point $a$ of the affine plane. Split just that point in $A$,
all lines in $B$, and the four lines through $a$ in $C$. The new
context sizes are $(10,24,16)$. The two copies $x,y$ of $a$ have no
common neighbors. For each copy of a $B$-line missing $a$, add a
zero-overlap contact to the copy of $a$ with **opposite** label.
This preserves triangle freedom. The only possible common neighbors
in $C$ would be split lines through $a$ and would need both labels
at once. There is still no common neighbor of $x,y$. They now cover
$B$ and miss exactly the eight unsplit lines of $C$.

Run `python3 -B -S control_far_split.py` for the integer Gram check.
It verifies rank 36, the state identities, orthogonality within
contexts, triangle freedom after extension and both miss counts.
The example uses a triangle-free extension and makes no assertion
of minimality or of full coverage by actual nonzero overlaps.

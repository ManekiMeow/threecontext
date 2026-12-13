# Large projection classes and repeated rays

Now allow **all** class sizes at a real centre with five
surviving bases. As in [§18](frame.md) count occurrences
with multiplicity. Assign consecutive angular positions
arbitrarily within any tie. Use slots $t$ at angular
positions $4t\bmod15$ as in [§102](five-columns.md).

**Theorem 111.1.** The column classification of §102 holds
for every such ordering if we add back the repeated word.
Thus through order 30 at most **twelve** forms suffice even
with ties. A repeated word can be necessary in this list
only when there is a class of size four and no class of size
five. If there is a class of size five we can always use one
of the eleven other words.

Indeed the two bounds on three-step and four-step spans
at the start of [§20](five-angles.md) hold without the
small-class hypothesis. Thus every basis gap is still at
least four steps. The proof by columns uses nothing else
until the two extreme cases. A class is a consecutive block
of slots separated by zero spacings, since the nonnegative
spacings in slot order sum to one quarter-turn. Five $A$
bases permit no consecutive zero spacings, so [§101](short-minimum.md)
excludes this case as before. For the repeated word use
[§76](repeated-minimum.md) if all class sizes are at most
three. With a class of size five there are two coincident
directions by §18. If the word is repeated, exchanging their
adjacent letters breaks the repetition.

Write $t_k$ for the number of classes of size $k$, and
$B,C$ for the numbers of bases of those types in §102.
In every ordering
$$
 t_3+2t_4+3t_5\le B+3C . \tag{1}
$$
Each slot strictly inside a block has zero spacings on both
sides, and cannot be incident to an internal step of one
slot within a basis. There are no such positions in an $A$
basis, at most one in a $B$ and three in a $C$.

## What changes when a ray actually repeats?

**Theorem 111.2.** Suppose two surviving bases share a ray.
The tied positions for that ray can be ordered so the two
bases are consecutive homes on a path of §102. Exchanging
these letters makes the two bases interlace and increases
the formal mark count $s$ by two. All shared rays can be
treated simultaneously.

Orient the shared ray as $(1,0,H)$ with $x$ vertical. The
other two rays in either basis have representatives
$$
 (-H,t,1),\qquad (-H,-(1+H^2)/t,1),\qquad t>0 .
$$
Neither has zero second coordinate since all three overlap
with $x$. The two positive parameters are different or
the bases coincide. The function $t\mapsto-(1+H^2)/t$
is strictly increasing. Thus in the two angular sectors
the orders of the other two pairs of letters agree.
One ordering at the tie makes the six letters alternate,
the other does not.

Use the nonalternating ordering. The degree argument of
[§103](mixed-windows.md) is purely on indices and still
identifies every noninterlaced pair, including in a repeated
word where there are none. In the parallel-triple case
$U=(0,4,8), V=(5,9,13)$, alternation could be restored
only by exchanging positions 13 and 0. These are not
adjacent. In a path the indices are
$$
 U=(0,4,u),\quad V=(5,9,v),\qquad
 u\in\{10,11\},\quad v\in\{13,14\}.
$$
The only exchange giving alternation is at $4,5$.
It turns the two four-step gaps $0,4$ and $5,9$ into
five-step gaps. The other changed gaps shrink from six
or seven steps by one. Thus two more positions are marked.
Here and below marks are defined by the index gaps even
when some corresponding trials are absent.

The two labels tied at a shared ray concern just one
pair of bases. Reordering a different tie does not change
their relative six-letter order, since two distinct bases
cannot share two rays. In particular if these two bases
also had two other coincident directions, the displayed
parameter formula would already make them identical.
The exchanges can therefore be performed successively.

## Two shared rays

**Corollary 111.3.** If the union of the five survivors has
only thirteen distinct rays, one ordering of the multiset
is the repeated word. The ordering making both shared
pairs noninterlaced has column parts $3,1,1$ or $2,2,1$.
Up to reversal and rotation, the two five-slot blocks start
six or seven slots apart.

Indeed $t_5\ge2$ by §18. In the nonalternating ordering two
different path edges are needed. This excludes the parallel
rows, which have at most one such edge. The rows with
$B+3C<6$ fail (1). Among the others just the stated two
rows have at least two edges. Both have $s=11$. Exchanging
the ties yields $s=15$, the repeated word. In that word
the column number identifies the basis. The two tied
letters of a block starting at $t$ have slots $t,t+4$,
since their four intervening right-angle steps make a full
turn. If the two blocks started five slots apart the same
two bases would share both rays. Disjointness of the blocks
leaves just the two separations claimed. Separation six
gives two shared pairs with one common basis, and seven
gives disjoint pairs.

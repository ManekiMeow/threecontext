# Which pairs can stop two of the fifteen windows?

Work with the eleven forms of [§102](five-columns.md) and the
fifteen trials of [§31](fifteen-tests.md). An original contact
stops a trial if it joins the target to a member of its
four-position window. Keep the orientation towards $x$.
Write $m(v)$ for the number of trials with target $v$, so
$m(v)=0$ for unmarked positions.

**Theorem 103.1.** For two interlaced bases the three pairs
of positions opposite in their alternating six-letter order
give a matching. At most one of the three has nonnegative
inner product. Only these pairs can stop trials by an original
contact, and a contact $v\perp w$ there stops precisely
$m(v)+m(w)$ trials.

For two bases that do not interlace, an original contact
can stop trials of **only one target**. On the paths of
§102 it can stop at most **one trial**. Between two parallel
triples in the exceptional rows it can stop at most two trials.
In particular all contacts serving two different targets
have to come from the interlaced matchings.

## The interlaced case

Read the six letters in angular order. No gap between
successive letters exceeds four, since four consecutive
positions use four different bases. Opposite letters have
circular index distance at least five, as two successive
gaps already span at least four. For a target in one basis,
every window lies strictly between its two other letters.
The second basis occurs there just once, at the opposite
letter. This proves the trial count.

If all six adjacent inner products are positive, put the
opposite pairs on the diagonal of the transition matrix and
apply the row argument of [§33](repeated-word.md). Otherwise
some adjacent gap of four has nonpositive inner product.
All gaps of four go in the same direction between the two
bases. Two such gaps of opposite types would either touch,
giving a basis gap of eight, or be opposite in the six-cycle.
In the latter case the two remaining pairs of consecutive
gaps each sum to at least four, giving a total of at least
sixteen.

List the bases in positive cyclic order as $U,V$, with the
nonpositive entry first, going from $U$ to $V$. The matrix is
$$
 U^\mathsf{T}V=\begin{pmatrix}a&b&c\\d&e&f\\g&h&j\end{pmatrix},
 \qquad a\le0,\qquad c,d,h,e,j>0.
$$
Indeed $c,d,h$ follow from the reverse gaps being at most
three, and $e,j$ from [§32](interlaced.md). As in
[§37](outer-tests.md), the approach of the first $V$ ray
to the second $U$ ray gives $g<0$ by §32. Orthogonality of
the first and last rows gives $b<0$, then $f=bg-ah>0$.
The three opposite entries are $b,f,g$. In particular
a nonpositive spacing leaves **no** opposite zero.

## Exactly which pairs do not interlace?

Each four-step gap in one basis omits one of the four
other bases from its interior. Longer gaps omit none. A
second basis cannot be omitted from two gaps, since all
three of its letters cannot fit strictly inside one gap
of at most seven steps. Thus the noninterlaced neighbours
of an $A,B,C$ basis number two, one, zero respectively.

For consecutive homes on a path of §102 put their central
slots at $0,6$. Their angular indices are
$$
 U=(0,4,u),\qquad V=(5,9,v),\qquad
 u=\begin{cases}11&A\\10&B^+\end{cases},\qquad
 v=\begin{cases}13&A\\14&B^-\end{cases}.
$$
They do not interlace. Likewise any two parallel triples in
the exceptional rows have indices $U=(0,4,8)$ and $V=(5,9,13)$
after rotation and exchange if necessary. These pairs give
all the required degrees.

## The two central rays have strictly negative inner product

For a path pair the only possible pair which could stop
trials in both directions is $0,9$. To see why even this
one is impossible, use the quarter-circle of slot spacings
from §20. Write $a,b$ for the angular excesses on the two
arms incident to central slot 0 in $U$, and $c,d$ for those
at slot 6 in $V$. Here an arm follows the slot order.
Specifically they run from
$$
 15-k\ \text{to}\ 15,\quad 0\ \text{to}\ 1,\quad
 5\ \text{to}\ 6,\quad 6\ \text{to}\ 6+l,
 \qquad k,l\in\{1,5\}.
$$
Each length is a sum of spacings. The slot advances are
one modulo four, so these are exactly the excesses over
right angles in the two bases. Let $D$ be the total spacing
from 6 to 15. The horizontal dot product of the two central
rays is $-\sin D$, since from slot 0 to slot 6 the direction
advances by six right angles plus $\pi/2-D$.

Both $a,d$ are at most $D$. They may overlap, even when
the two bases are disjoint. But $a,b,c$ occupy disjoint
arcs and leave the interval from 1 to 5. So do $b,c,d$.
This omitted interval has positive length, since zero
spacings cannot run four in a row. Consequently
$$
 H_0^2 H_9^2
 =\frac{\sin a\sin b\sin c\sin d}{\cos(a+b)\cos(c+d)}
 <\sin a\sin d\le\sin^2 D .
$$
The subscripts on heights are angular indices.

For parallel triples the centres are at angular indices
$4,9$, hence at slots $1,6$. Here the projected product is
$-\sin D$ for $D$ the length from slot 1 to 6. This arc
contains the outgoing arm of the first triple and the
incoming arm of the second. All four arms are disjoint
with a positive gap left over. The same calculation with
these two arms in the numerator gives the strict negative
sign again.

## The remaining windows

On a path, target 0 has windows starting at 5 and 6,
and also 7 for $u=11$. They contain 5 only in the first
window and 9 in all the others. Target 4 occurs only for
$u=10$ and sees $v$ in its sole window. The third letter
$u$ is unmarked. Reflection $i\mapsto9-i$ gives the other
direction, interchanging the roles of $u,v$. Thus after
excluding the central pair each possible contact stops
at most one trial.

For parallel triples target 4 sees 9 once and 13 twice.
Target 9 sees 4 once and 0 twice. There are no other
targets in these two bases. This proves the theorem.

In particular the strict negative signs also exclude a
contact with a replacement of equal or smaller height
pointing as the other centre. A higher replacement or a
chain through pole pairs still needs separate treatment.

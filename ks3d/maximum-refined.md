# A distinct maximum conflict even with two repeated rays

Use [§79](maximum-choices.md), over either field. Keep all
orthogonality constraints and choose an arbitrary maximum
in each of the $h$ surviving bases. Let $c$ count occurrences
beyond the first of each ray in those bases.

**Theorem 113.1.** If
$$
 n<23+2h-c ,
$$
two **distinct** chosen rays conflict directly or by a
chain through pairs at poles. Their probabilities at $x$
sum to at most one. In particular this holds at **every
real centre with five survivors through order 30**,
including both shared rays of [§111](large-columns.md).

Suppose no two distinct choices conflict. Put $x=1$ and
take the shortest obstruction from §79. It begins and ends
at the same selected ray $q$. Put $p=p_q\ge1/3$. There
are at least seven distinct internal pole lines, and both
members of every internal pair have probability **strictly
above** $p$. No chosen member occurs in any such pair, by
shortening at that member.

For each surviving basis write $p^{(2)}$ for its second
largest probability. Put
$$
 b(p)=\#\{F:p^{(2)}(F)>p\}.
$$
Among the $3h-c$ distinct survivor rays, at most $b(p)$
can occur in the internal pairs. Indeed a basis can supply
at most one, by the unit probability sum and exclusion of
its chosen maximum. Supplying even one requires a second
probability above $p$. In particular **no basis in which
$q$ was chosen can supply one**. Therefore $b(p)\le h-1$.
Counting $x$, seven poles, fourteen members of pairs and
the remaining survivor rays gives
$$
 n\ge 22+3h-c-b(p)\ge23+2h-c.
$$
This proves the theorem. One can retain $b(p)$ or replace
$p$ by the smallest maximum on the list to obtain a bound
independent of which choice started the return.

For five real survivors [§18](frame.md) gives $c\le2$.
Even at $c=2$ the rightmost bound is 31. Thus the
distinct-endpoint conclusion holds for every tie breaking.
It is a necessary condition and does not by itself rule out
five survivors.

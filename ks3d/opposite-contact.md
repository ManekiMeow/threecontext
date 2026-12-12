# An opposite pair is forced

**Theorem 40.1.** Assume a real KS set of at most 30 rays with the
minimal required family of §19, five surviving bases at $x$, a repeated
five-letter word in projection order and five triple classes. Then
**some $L_i$ and $R_i$ are perpendicular**. In particular, $x$ lies
in their plane and their squared overlaps with $x$ sum to one.

We sharpen the [ten-target count](outer-count.md) to

$$
A\ge2+N+2B+J,\qquad N+2B+h+J\le3+e .
$$

The sign of $J$ has changed. A negative spacing that requires a
double replacement makes the count **harder** to meet. Indeed $N,B\ge1$
imply $e\ge h+J$, and if $e=0$ then $J=0$ in contradiction to
[Theorem 39.1](outer-flip.md).

## Two exclusions for a pair of replacements

By cyclic symmetry take the spacing to be 0, and call the heights of
its replacement rays $u,v$ pointing as $R_0,L_1$ respectively. Thus
$uv=X_0$. Write $C_i=\cos(a_i+a_{i+1})$ as in §37. The complete
list of potential distance-six contacts with outer targets is

| | first | second |
|---|---|---|
| $u$ | $u R_2=C_0$ | $u R_3=C_3$ |
| $v$ | $v L_4=C_4$ | $v L_3=C_1$ |

**Each column admits at most one contact.** For the first, the
height formulas of [§35](five-triples.md) give

$$
(uv R_2 L_4)^2
=\frac{X_0^2}{Y_4Y_0}\,Y_2^2 X_1X_4
<C_0^2 C_4^2 .
$$

Indeed $X_0<Y_4,Y_0$. Also $C_0=\sin(a_2+a_3+a_4)$ exceeds
both $Y_2$ and $X_4$, while $C_4=\sin(a_1+a_2+a_3)$ exceeds
both $Y_2$ and $X_1$. For the second column,

$$
(uv R_3 L_3)^2
=\frac{X_0^2}{Y_4Y_0}\,X_3 X_2 Y_3Y_1
<C_3^2 C_1^2 .
$$

Here $C_3=\sin(a_0+a_1+a_2)$ exceeds $X_2,Y_1$, and
$C_1=\sin(a_3+a_4+a_0)$ exceeds $X_3,Y_3$. All these inequalities
are strict because the five gaps are positive and sum to $\pi/2$.

## Charging the pair together

Use the choices in §38 attaining $J$. Reserve both extras for each
double replacement at a negative spacing. These are distinct across
spacings, as each oriented outer direction pays at only one spacing.
The $N-J$ single negative replacements supply at most one target each,
and the $J$ double replacements at most two each by the table. There
are at most $4-g-J$ remaining extras after also assigning the $P$
lower replacements at positive spacings. Thus

$$
10 \le A+2(P-B)+(N-J)+2J+2(4-g-J)
   = A+8-N-2B-J .
$$

Combining with $A\le5+e-h$ proves the asserted inequalities. The plane
claim follows from the opposite horizontal directions and orthogonality.

This argument allows arbitrarily unequal gaps. It leaves the cases
with at least one $K_i=1$. For example if there is exactly one, then
$(N-1)+2(B-1)+h+J\le1$, so the middle contact is unique.

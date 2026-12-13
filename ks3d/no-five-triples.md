# Excluding five triple classes in the repeated order

**Theorem 44.1.** A real KS set of at most 30 rays with the minimal
required family of [§19](minimal-family.md) cannot have a centre $x$
with five surviving bases, five triple classes of projections modulo
a quarter-turn and a circular order repeating the same five different
bases three times.

The final obstruction is a strict product inequality. It contradicts
the necessary contacts in §43. We give a short route from §40 that
also avoids the case analysis of §§41–43.

## A contact rules out its neighbours

Use [§35](five-triples.md) and the three ratios of
[§42](seven-contacts.md). For example
$s_1=R_2 M_3/\cos a_2$ tests the distance-seven pair $R_2,M_3$.
The height equations give

$$
K_0^2=\frac{X_0 X_4 Y_0 Y_3}{Y_1Y_2},\qquad
s_1^2=\frac{X_1Y_1Y_2Y_3}{X_0 Y_4\cos^2 a_2}.
$$

It follows that

$$
\boxed{(K_0s_1)^2
=X_1 Y_0\,\frac{X_4}{Y_4}
   \left(\frac{Y_3}{\cos a_2}\right)^2 < 1 .}
$$

Indeed all five gaps are positive and sum to $\pi/2$, so $X_4<Y_4$
and $Y_3=\sin(a_3+a_4)<\cos a_2$. Reflection gives $K_0t_4<1$.

Thus whenever $K_0=1$, neither adjacent class can supply a **new**
outer target at distance seven. The only remaining possibilities
there are $t_1=1$ and $s_4=1$, covering $L_0$ and $R_0$ respectively.
Both targets are already covered by each other. This argument
rotates to every class.

## Counting distinct targets

Write $A_*$ for the number of distinct outer targets covered by
direct distance-seven contacts, counting a target only once even
if it has two contacts. The proof in [§40](opposite-contact.md)
counts a union of sets of targets, so gives

$$
10\le A_*+2(P-B)+(N-J)+2J+2(4-g-J),\qquad
A_*\ge2+N+2B+J\ge5 .
$$

By §40 some $K_i=1$. There are at most two, necessarily adjacent
if two, since $K_i K_{i+2}<Y_i^2<1$ by §37.

* With only $K_0=1$, the two adjacent classes contribute no new
  targets. Classes 2 and 3 contribute at most one each by Lemma 33.2.
  Thus $A_*\le2+2=4$.
* With $K_0=K_1=1$, classes 4 and 2 contribute no new targets.
  Only class 3 can add one, so $A_*\le5$. But $D_0=1/X_0^2>1$
  and the product of the middle heights there is
  $M_2M_4=Y_4Y_0/(D_0 X_0)=X_0Y_4Y_0<\cos(a_2+a_3)$.
  Hence spacing 0 is among the $P-B$ spacings each allowed two
  targets in the count. By §37 at most one of the pairs
  $R_0,R_2$ and $L_4,L_1$ can contribute via originals or lower
  replacements. Either pair has a target already counted in $A_*$.
  So the term $2(P-B)$ can be reduced by one, requiring $A_*\ge6$.

Both cases are impossible. In particular the repeated word with
all class sizes at most three now needs **two, three or four** triple
classes by [§34](two-triples.md). Other words and larger projection
classes require separate arguments.

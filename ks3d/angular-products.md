# Algebraic obstructions at each centre

The [binary test](quadrant-implications.md) applies for every $h_x$.
It gives a reduction to a finite collection of **nonidentical** equations in
the angles alone, before choosing the heights of any additional alternatives.

Fix the following discrete data at $x$.

* Group the oriented projections of survivor occurrences into classes modulo
  $\pi/2$. Record which quarter-turn in its class each occurrence uses.
* Include the horizontal directions of pairs of poles with no survivor
  contacts when both poles have alternatives. Each such pair adds one class.

No other independent angle is needed for an active pair of alternatives.
Its pole has a survivor contact, has a perpendicular mate with such a contact,
or lies in a new class just listed. Otherwise it can be disabled as in §21.
The new classes cost at least six rays each, since neither pole can occur
in a survivor or have a survivor among its alternatives.

**Theorem 22.1.** At every centre of a real KS set, at least three different
pairs of survivor occurrences from different bases satisfy the angular
product test below. Each equation is nonidentical on independent class
angles, even if some of the classes repeat in multiple bases. Thus for any
fixed finite incidence pattern the possible shapes lie in a proper algebraic
subset of the space of these angles, in sine and cosine coordinates.
The equations need not be algebraically independent.

## Eliminating the heights

Use the notation of §21. Let $v$ be in survivor $(v,a,b)$ and $w$ in a
different survivor $(w,c,d)$. Put $K_{ij}=(r_i\cdot r_j)^2$. Distinct
members of one survivor have different classes. Orthogonality gives

$$
\rho_v^4=\frac{K_{va}K_{vb}}{K_{ab}}.
$$

A chain of §21 gives an ordered sequence of projection lines from $v$
to $w$, using only active pair lines in between. The horizontal dot
products multiply to $-\rho_v\rho_w$ with the actual signs. For its
successive steps $e$ this forces

$$
\boxed{\displaystyle
 K_{va} K_{vb} K_{wc} K_{wd}
 =K_{ab}K_{cd}\prod_e K_e^2 .}
$$

One can insist on nonzero factors, on opposite signs of the endpoints
in the two quadrants, and on $K_e<1$ at every step of a chain of length
at least two. The last condition follows from strict increase and
shortening at the last contact. For an internal visit to an alternative
pair, both heights must also obey the endpoint bounds. In the direction
from $v$ to $w$, chosen members lie strictly between $\rho_v$ and
$1/\rho_w$.

## Why the equations have content

First exclude chains with identically zero factors. For each distinct
class $\ell$ take its angle $\alpha_\ell$ modulo the quarter-turn, with
a local choice of representative. Write $z_\ell=\exp(2i\alpha_\ell)$.
Then for different classes $i,j$ the two possibilities for $K$ are

$$
\frac{(z_i+z_j)^2}{4z_i z_j},\qquad
-\frac{(z_i-z_j)^2}{4z_i z_j}.
$$

They have different irreducible factors in the Laurent polynomial ring
over $\mathbb C$. Distinct unordered pairs of classes also give distinct
factors. Within one class a nonzero $K$ equals 1. Equality on an open set
of real angles would imply a Laurent polynomial identity, by varying one
angle at a time.

Count the multiplicities of these binomial factors. The left has eight,
while the right has four plus four per nonconstant step. Thus an identity
requires exactly one nonconstant step. By the strict step condition only
a direct edge between different classes remains possible.

For such an identity the factor from $K_{ab}$ must cancel one from $K_{wc}$
or $K_{wd}$, as neither $K_{va}$ nor $K_{vb}$ uses the pair of classes
of $a,b$. Likewise $K_{cd}$ must match $K_{va}$ or $K_{vb}$. Therefore the
two bases use the same three classes. Indeed the class of $w$ is one of
the classes of $a,b$, and the class of $v$ one of those of $c,d$. The
remaining third class is common.

By the three-angle reconstruction in [§12](rooted-bases.md) the two bases
then differ by a common quarter-turn, half-turn or three-quarter-turn.
With a half-turn, the horizontal dot product between these different
groups is positive instead of negative, so a direct contact is impossible.
An odd quarter-turn exchanges the sine and cosine factors for the two
groups, and contact would require their gap to equal $\pi/4$. That is
itself a nonidentical equation. This proves the claim. In particular,
the apparent tautology from using an edge **inside** one basis has been
excluded. If a ray is shared by two bases, the two distinct occurrence
labels in the test still give the stated restriction.

## A quantitative cover test

For an occurrence $v$ let $a_v$ be the gap between the other two classes
of its basis on the circle of length $\pi/2$, using the arc avoiding its
own class. In the random choice of §21 the probability of choosing $v$ is

$$
\lambda_v=\frac14+\frac{a_v}{2\pi}.
$$

Indeed it is eligible for a length $\pi/2$ of the orientation circle
of length $\pi$, and uniquely eligible for length $a_v$. To see the
latter, order the three unoriented lines on the circle of length $\pi$.
Their successive gaps are the complements to $\pi/2$ of the three class
gaps. For an interval of length $\pi/2$ to contain only $v$, its left and
right boundaries must lie between $v$ and its respective neighbours.
The available range is the sum of those two adjacent line gaps minus
$\pi/2$, equal to $a_v$.

Write $\delta_{vw}\in[0,\pi]$ for the angle between the **oriented**
projections. They can be eligible with opposite signs for a length
$(\delta_{vw}-\pi/2)_+$ on that same circle. Thus any proposed list $P$
of unordered occurrence pairs containing all possible obstructions must obey

$$
1\le \sum_{\{v,w\}\in P}
\min\left(\lambda_v,\lambda_w,\frac{(\delta_{vw}-\pi/2)_+}{\pi}\right).
$$

For a stronger test replace each summand by the actual joint probability
of selection with opposite signs. This integrates a step function with
values $0,1/4,1/2,1$ on the angular intervals of the two bases. Count one
pair only once, regardless of how many paths it admits.

These are reductions for a fixed geometric pattern. A proper algebraic
subset can contain a KS set. In particular it would be incorrect to
discard special angles just because a generic shape is colourable.

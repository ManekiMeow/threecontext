# A nonuniformity bound and contact equations for five triple classes

Use the repeated word with five triple classes from
[§35](five-triples.md), now at order at most 30 and with the required
family of §19. Write $d_i=a_i+a_{i+1}$, with indices modulo five.
Keep $L_i,M_i,R_i$ for the heights of the first, middle and last
occurrences of class $i$.

**Theorem 36.1.** Some gap must exceed $\pi/9$ (20 degrees). More
precisely, at least one of the following equations is necessary.

* For some $i$,
  $M_iM_{i+2}=\cos d_i$, necessarily with $d_i<\pi/4$.
* There are exactly two missing spacing contacts. The two remaining
  extra rays form one pair on a middle line $k$. For some choices
  $i\in\{k-2,k+2\}$ and $j\in\{k-1,k+1\}$,
  $M_iM_j=|u_i\cdot u_k|\,|u_j\cdot u_k|$, where $u_l$ is the unit
  horizontal direction of middle member $l$. One factor is the cosine
  of a two-gap sum, the other the sine of a single gap.

All heights in these tests are already fixed by the five gaps.

## A selection of the five middle members

Each survivor has one middle member. These members need not be
eligible in any single quadrant. Put $x$ at zero and in each of
the five frames through $x$ select the pole **along** the middle
projection line. This leaves alternatives active only on these five
lines. In fact there is no further required frame by §19, and extra
poles have no survivor contacts. An unpaired one can be selected.
Any further perpendicular pole pair with alternatives at both ends
would cost at least six rays, impossible with the four places left.
One can therefore select the occupied end of any such pair.

The next middle direction is a turn of $3\pi/2+a_i$ from the present
one. Hence

$$
u_i\cdot u_{i+1}=X_i,\qquad
u_i\cdot u_{i+2}=-\cos d_i .
$$

Try selecting all five middle members. If they conflict we have the
first equation. The formula in §35 gives

$$
M_i^2 M_{i+2}^2
=Y_i^2\,\frac{Y_{i+2}Y_{i+3}}{X_{i+2}X_{i+4}}
>\sin^2 d_i ,
$$

so equality with $\cos^2 d_i$ requires $d_i<\pi/4$.

Otherwise consider the remaining active pairs. Those containing a
survivor are already met. By §35 and Proposition 20.3 at least two
extras are needed on the **outer** lines to pay for missing contacts.
Indeed every spacing has just its two triple classes at its boundaries,
and the offending rays there point in the outer directions. A class
inside a spacing with active alternatives would require a new pair
of poles occupied on both sides, which was excluded above. In applying
§20 one may always disable extra poles with no contacts in this way.

Thus there is room for just one remaining pair of two extra rays.
Both choices must conflict with the selected middle members. Neither
can be perpendicular to the middle member on its own line, or it
would already be its mate. The member pointing along $u_k$ needs
an obtuse contact and the one pointing oppositely needs an acute
one relative to $u_k$. Multiplying the contact equations cancels
their reciprocal heights, giving the second alternative. The pair
costs two places, leaving exactly two for the missing contacts.

## Excluding all gaps at most 20 degrees

Suppose $a_i\le\pi/9$ for all $i$. Then

$$
\pi/6\le d_i\le2\pi/9,\qquad
d_i+d_{i+3}=\pi/2-a_{i+2}\ge7\pi/18 .
$$

Thus $\sin d_i\sin d_{i+3}\ge\sin(\pi/6)\sin(2\pi/9)$,
by monotonicity and concavity of log sine at fixed sum. This gives

$$
M_i^2=\frac{\sin d_i\sin d_{i+3}}{\sin a_{i+2}}
\ \ge\ \cos(\pi/9)>\cos(\pi/6).
$$

Neither contact equation can hold since every factor on the
right is at most $\cos(\pi/6)$. This proves the bound.

## Which member can pay for a missing contact?

The two opposite copies at the ends of a spacing have a useful
additional relation. The first member of class $i$ and last of
class $i+1$ are five slots apart, hence in the same survivor. Thus

$$
L_iR_{i+1}=X_i,\qquad
D_i:=\frac{R_i L_{i+1}}{X_i}=\frac{Q_i}{Q_{i+1}},
\qquad Q_i=\frac{R_i}{L_i}.
$$

For a missing contact, $D_i\ne1$. If just one of its two endpoints
is replaced by an extra ray giving the contact, that ray has the
original height divided by $D_i$. In particular if this ray is
the mate of a survivor, then for $K_i=L_iR_i$,

$$
\begin{array}{c|c|c}
\text{replaced height} & \text{necessary equality}&\text{consequence}\\
\hline
R_i & K_i=D_i & K_{i+1}=X_i^2\\
L_{i+1} & K_{i+1}=D_i & K_i=X_i^2
\end{array}
$$

This follows from $K_iK_{i+1}=D_iX_i^2$. Replacing both ends by
survivor mates cannot work, as their product would be $1/X_i>1$.

If the second alternative of Theorem 36.1 is needed, exactly two
outer extras pay for two spacings. They are either two survivor
mates, subject to the table, or one pair on the shared outer line
of two consecutive spacings. In the latter case the two spacing
ratios are $D_{i-1},D_i$ and the pair is on class $i$. Its height
product gives $K_i=D_{i-1}D_i=1$ by §35. Thus the original opposite
members there are themselves orthogonal.

These tests leave the large-gap shapes open. In particular a solution
of one of the contact equations alone does not supply a KS set.

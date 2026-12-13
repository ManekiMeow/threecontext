# The repeated order needs at least 29 rays

**Theorem 49.1.** In a smallest hypothetical real KS set with
$n\le30$, take a centre with five surviving bases in the minimal
family. Suppose their projections have the repeated five-letter
order and all classes have size at most three. Let $d$ count
double classes and $u$ poles **without** a perpendicular partner
among the poles. Then

$$
\boxed{n\ge29+d+u.}
$$

In particular at order 29 there can be no double class or extra
pole. At order 30 a single double class leaves no room for any
extra pole. The argument also gives a shorter route to §47.

## Reduction to poles on the original classes

Use $t,z,h,p$ and the tests and marks of [§46](repeated-budget.md),
now allowing $d=0$. Write

$$
Q=n-16-2t-2d,\qquad p=10-2t-d+z,\qquad Q-p=n-26-d-z.
$$

The one-ray-per-spacing estimate still applies before making
the marks. As $Q-p\le4$, no additional pair of perpendicular
poles in a class without occurrences can be active on both lines.
Indeed both poles would need alternatives, costing at least six
rays to pay at most one spacing. As every pole must occur in a
required basis, such a pair cannot occur at all.

As in §46, two perpendicular poles in a singleton class cost at least
five, or six to pay any spacing, and can pay at most twice. This
is possible only for $n=30,d=z=0$, spending all four places beyond
the spacing count. There can be no unpaired pole as that would
itself cost a place beyond this count. The asserted bound already
holds in this case. Henceforth the poles are just the required
frames and unpaired poles. We can use exactly the same marks as
in §46, including its rule disabling unpaired poles' alternatives
unless the occurrence is chosen.

## A full mark also restricts the opposite mate

Let $D,L$ be as in [§48](coplanar-windows.md). Again set aside
$D$ and the endpoints of direct distance-six contacts. For each
pair let $c$ count remaining targets blocked by its extras, and $m$
be the total mark weight. We now count $c+2m$.

For a full mark pointing as 0 in the outgoing direction let $y$
be the replacing height, $H_j$ the original heights. Its contact
at the spacing implies $y H_4\le\sin a$, where the projected angle
from 0 to 4 is $\pi/2+a$. Its opposite mate cannot block target
14. Otherwise for $\delta$ the angle from 14 to 0,

$$
H_{14}=y\cos\delta,\qquad H_{14}H_4=\sin(a+\delta),
\qquad yH_4=\sin a+\cos a\tan\delta>\sin a.
$$

Together with the exclusion of target 9 in §46, this removes
residue 4 from both members' lists. Thus a pair of two extras
in a double or triple with a single full mark has $c\le2$ even
when the other spacing endpoint was also replaced.

## Two units per extra

We claim

$$
\sum(c+2m)\le 2(Q-u)+h+f
$$

where $f$ counts unmarked mates of survivors blocking three remaining
targets apiece.

* On a double or triple line an unmarked pair of two extras
  covers at most four targets. Indeed pick an occurrence on the
  line. The aligned extra can cover only index distances six or
  seven, and the opposite member can cover only the nearby targets
  of §46. Both lists avoid the occurrence's own basis residue.
  Use the one-contact-per-basis property of the pair.
  With a single half mark the union uses at most three residues
  by §46. With a single full mark apply the new exclusion above.
  In all three cases $c+2m\le4$.
* An unmarked extra paired with a survivor costs at most two,
  with one more unit for each counted by $f$. An unpaired pole
  itself is left out of the budget. At a singleton only an aligned
  extra can block. Unmarked pairs of two extras give at most four
  targets. A marked ray has at most two (at distance six), losing
  one for each full mark. Thus $c+2m\le4$ even with marks from
  both sides. A mate of the singleton occurrence cannot block.
* The remaining marks are on strictly positive opposite classes.
  In one such class they can be on a pair with two marked members
  or on one or two individual mates of survivors. Label the two
  outer positions 0 and 7. For a full mark their only possible
  remaining targets are 6 and 1 respectively. A half mark allows
  one more target per direction, compensated by one less unit
  in $2m$. Only one of 6 and 1 can be blocked by these marks,
  even with half marks. For a single pair use their common basis.
  For two survivor mates use the strict cosine product argument
  of §47, which only needs the two contacts. Hence at most one
  additional unit is needed in each of these $h$ classes.

Any marked pair already covered by the first bullet needs no further
allowance. This proves the claim.

There are at most $10-2h-L+2z$ targets set aside. By §48,
$f\le L+h$. Therefore

$$
\begin{aligned}
15&\le 10-2h-L+2z+2(Q-u-p)+h+f\\
  &=2n-42-2d-2u-(L+h-f)\\
  &\le 2n-42-2d-2u .
\end{aligned}
$$

Integrality gives the result. In particular at $n=29+d+u$
the total slack is at most one, including $L+h-f$.

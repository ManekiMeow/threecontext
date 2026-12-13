# At least seven rays beyond the spacing payments

**Theorem 82.1.** In the real setting of [§78](five-short-bases.md),
if all five survivors have angular index gaps $4,4,7$, then
$$
 E=n-16-2D-3(5-D-k)\ge7 .
$$
Through order 30 this leaves only
$$
 (D,k)=(2,2),\ (3,2),\ (1,3),\ (2,3).
$$
Here $D$ counts double classes and $k$ counts direct contacts
between facing outer members of consecutive survivors.

Suppose $E\le6$. Use the two split pairs forced by
[§80](two-interior-cuts.md) at $x=1$. We now put $x=0$.

## An independent choice

All five $M_i$ are mutually compatible. Adjacent ones have
positive projected dot product. For $j=i+2$ use the angle $C$
of §80 for the two middle directions. Its arc contains the
parts of lengths $a_i$ and $b_j$. Thus
$$
 H_{M_i} H_{M_j}<
 \sqrt{\sin a_i\sin b_j}<\sin C ,
$$
by $\cos d_i>\sin a_j$ and $\cos d_j>\sin b_i$. So their
inner product is strictly negative.

The spacing payments outside the split pairs can all be
disabled for this choice. Each paid spacing costs at least
three, with at most one ray spare **in total**. It has a pole
with a pair, and that pole cannot have a perpendicular partner
among the poles. Indeed neither pole would be in a required
frame and at most one could have a survivor contact, so two
such poles with their required alternatives would cost at least
five. Select the pole. No selected middle member is on its
alternative line. The only remaining possible pair outside
the split lines is a single survivor mate at a double, where
we can select its pole. A new pole with a pair costs at least
two. No extra pole away from required frames can occur without
a pair by [§19](minimal-family.md).

Suppose both splits concern the same survivor $j$. The pair
on the untranslated copy has no survivor contact at its pole.
Select that pole. If the other pole is unpaired with no
survivor contact, select it as well. Otherwise the remaining
pair is on the middle line of $j$ or on a line perpendicular
to the first split line. Take its member in the orientation
of §80, possibly $M_j$ itself. This is compatible with all
five middle choices by [§81](both-copies.md). Select a pole
in each remaining required frame. This gives a colouring.

## Different survivors

By Lemma 80.1 both splits cost three. Thus $E=6$, all the
payments have exact cost three, and no other alternatives
remain. The split poles are unpaired.

For target $M_i$ use the middle of its three windows from
[§31](fifteen-tests.md). In angular order it is
$$
 W_i=(M_{i-2}, R_{i-1}, L_{i+1}, M_{i+2}).
$$
Indeed the three angular positions in survivor $i$ are
$-3i,4-3i,8-3i$ modulo 15. The window lies in a generic
quadrant $Q$ with $M_i$ opposite. Each consecutive pair
of bases can have at most one contact, since two zeros of
a three-dimensional orthogonal transition matrix force a
shared ray. With $k\ge1$ of these pairs using their contact
at the spacing, at most $5-k$ targets can contact an outer
member of their window. Fix a target with no such contact.

Select the five choices $M_i,W_i$. Settle the required frames
by selecting the pole whose line meets $Q$. Select each
unpaired pole unless perpendicular to a choice. For any
remaining active pair take the member pointing into $Q$.
All the active lines meet $Q$ and these pairs contain no
survivor. Only a contact with $M_i$ could spoil this selection.

* A split pole can be active only on the line of a selected
  middle member. On the target's own line its only possible
  blocker would be the target's mate, impossible in a pair
  of two extras. On another middle line its chosen ray points
  as that middle member, so §80 excludes the contact.
* A payment pole can be active only at $R_{i-1}$ or $L_{i+1}$.
  Its chosen extra must pay the corresponding spacing, since
  it is the sole extra in that direction. It therefore
  contacts $L_i$ or $R_i$ respectively. There is no extra
  at the opposite end of that spacing. The same extra cannot
  also be perpendicular to $M_i$, since it would then be
  the third original member of survivor $i$.

This is again a colouring. The claimed list follows from
$D+3k\ge8$, $D\ge1$, $D+k\le5$ and [§79](maximum-choices.md).

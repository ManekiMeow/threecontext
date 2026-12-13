# At most one split pair can use a middle member

Use the five short bases of [§78](five-short-bases.md) and
the notation of [§80](two-interior-cuts.md). First allow
arbitrary $E$. As before $J$ is the contradictory component
at $x=1$ with survivor choices $L_i,R_i$ and $T=T_J$.

**Lemma 83.1.** At most one split pair of $J$ contains an
original middle member. Thus $s$ distinct interior splits
of the copies belonging to survivors in $J$ cost at least
$3s-1$.

Suppose a split pair uses $M_j$. Its survivor pair also belongs
to $J$ by the definition of a split. Put $d=d_j$. Even
discarding the entire numerator of the winding bound gives
$$
 T\le\frac{1}{\cos^2 d\sin^2 d},
$$
since the product of the other $c_i$ is at least the cosine
of the sum of their angles, hence at least $\sin d$.
Consequently
$$
 1\le T H_{M_j}^2\le\frac{1}{2\cos^3 d(1+\cos d)} .
$$
This is impossible for $d\le\pi/4$. At most one interval can
be larger. Its middle member has just one possible pole and
mate, proving the lemma.

## With seven rays after the spacing costs

**Proposition 83.2.** If $E=7$, the two splits use exactly
five rays. For one $j$ there is a split pair containing $M_j$,
and one pair of extras on the untranslated copy of its interval.
The two remaining rays must be the mates of the two original
members of a single double class, in required pairs.

There are exactly two splits by §78 and Lemma 83.1. Suppose
they cost six. We detail why [§82](seven-interior.md) still
applies with one spare.

* No further pole is possible. At a double a single added
  mate cannot obstruct a trial. Select its pole unless the
  original member is chosen, in which case the pair is
  already met. A mate added on a line with a payment pair
  or a split pair is likewise met whenever the pole is forced
  by the original member. In the case of two perpendicular
  split lines of the same interval the all-middle choice
  already selects $M_j$.
* For splits at different survivors, $T<8/5$ still follows
  from the two split factors. The unsplit intervals of
  survivors outside $J$ still have no interior cuts. Hence
  §80 and the window argument of §82 apply without change.
  For splits at one survivor the pinning in §81 likewise
  sees no additional cut, so the all-middle choice works.

Thus the splits cost five, necessarily at the same survivor
by the different-survivor bound $T<8/5$ and the three heights
in Lemma 80.1. Put $w=\sec d_j$, $t=(1+w)/2$. We will use
$$
 \frac95<w\le3,\qquad
 T\le t^2\le4,\qquad H_{M_j}\ge\frac12 .
$$
Indeed $1\le T H_{M_j}^2\le t^2(t-1)$ excludes $t\le7/5$.
The proof of $w\le3$ in [§81](both-copies.md) still works.
A new cut in either copy at $j$ would require a pole and
two extras, since $M_j$ is already paired. Even a further pair
on its line makes no new cut.

## The two spare rays

Try all five middle members again. At the split lines take
$M_j$ and select the pole of the untranslated split. Elsewhere
select unpaired poles except those forced by middle members,
and disable the occupied side of a double whenever possible.
Any failure requires one of the following uses of the two rays.

1. Both sides of the same double have alternatives, necessarily
   the mates of the two originals.
2. Another pair of two extras occurs at the pole of $M_j$.

Indeed a new pole can only come with the mate of an original
and is harmless. The perpendicular partner to a payment pole
would need three more rays, since a payment at an end uses
the only line there with a survivor. At an interior payment
there is no survivor. The same argument works for the split
poles if they are unpaired. Additional pairs at poles we can
select do not matter.

Case 2 cannot block the trial. To block both choices in the
new pair, the member pointing as $M_j$ must contact a middle
member two indices away and the other one a middle member
one index away. Neither can block $M_j$ on its own line.
The two contact magnitudes in projection are each at least
$\min(\sin a_j,\sin b_j)\ge1/T\ge1/4$ by §80 and the
adjacent turn formula there. They multiply to the product
of the two contacted heights.

But the other angles $d_i$ sum to less than $\pi/5$, since
$\cos d_j<5/9<\sin(\pi/5)$. For two distinct such indices
$i,l$,
$$
 H_{M_i}H_{M_l}
 \le\frac{d_i d_l}{4\sqrt{\cos d_i\cos d_l}}
 \le\frac{(\pi/5)^2}{16\cos(\pi/5)}<\frac1{16}.
$$
This excludes case 2 and proves the proposition.

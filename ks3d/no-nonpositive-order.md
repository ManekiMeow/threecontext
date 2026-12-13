# A positive opposite pair is necessary

**Theorem 64.1.** Under the hypotheses of [§59](only-frames.md)
the repeated order must have **at least one strictly positive
opposite pair**. Equivalently the squared overlaps with the
centre of the two outer rays of some triple sum to more than one.

By §§60–63, $h=0$ requires $t=4,z=0$ with consecutive singleton
slots $0,1,2$. The charged spacings start at slots 5 and 11.
We prove a slightly stronger local result for this row.

## Two nonnegative long pairs seven slots apart

In the slot notation of §§51 and 63, $S_i$ means
$H_iH_{i+2}\ge T_i=\cos(a_i+a_{i+1})$.

**Lemma 64.2.** In the repeated order with class sizes at most
three, $S_i$ and $S_{i+7}$ together require $a_{i+4}>0$.

Translate $i$ to zero. The two tests require
$$
 H_0 H_9 F_2\ge T_0T_7.
$$
But $F_2$ is the cosine of the sum of all gaps outside $2,\ldots,6$.
This sum includes the two angle sums for $T_0,T_7$ and others
with positive total. Hence $F_2<T_0T_7$. If $a_4=0$, the
five-gap sines satisfy $F_0\le F_{14}$ and $F_4\le F_5$, giving
$$
 H_0^2H_9^2=\frac{F_0F_4F_{10}F_9}{F_{14}F_5}<1 ,
$$
a contradiction.

## A compulsory pair on a middle line

Take the row $0,1,2$ of §61, initially with arbitrary $h$.
Use $x=0$ and choose the five slots $1,4,7,10,13$, one per
basis. These have angular index distances three and six. Three
is too short for a contact and $z=0$ excludes all direct contacts
at six. Choose the pole along the middle projection in every
frame. This disables every outer alternative, and all middle
pairs containing survivors are already met. Thus some middle
line needs a **pair of two extras**.

**Proposition 64.3.** The two charges cannot both use full
marks in pairs of two extras.

Suppose they do. They use different triples by §61. The middle
pair takes the last two places. We record the possible targets
outside the set of §48 covered by long pairs. This follows from
§§46 and 49 by multiplying angular index differences by four.
The last column allows every potential distance-six target of
the lower member, even when $h>0$.

| full mark | mate points as | possible targets of mate | of lower member |
|---|---|---|---|
| 5 | 3 | $9,12$ | 14 |
| 6 | 8 | $2,14$ | 12 |
| 11 | 9 | $0,3$ | 5 |
| 12 | 14 | $8,5$ | 3 |

By Lemma 63.2 none of $S_{14},S_0,S_1$ holds. Thus position
1 needs the middle pair. A pair on a middle line at $j$ has its
aligned targets at $j\pm2,j\pm6$ and its opposite targets at
$j\pm4$ by §33. The only possible middle slots are therefore
7 and 10. Reflect by $j\mapsto2-j$ if necessary to use 7.
Its aligned ray contacts 1. Neither member can also contact
6 or 11, which belong to the same basis.

## Two exact long contacts force a strict short sign

Positions 6 and 11 must be covered by nonnegative long pairs.
Since at most one start per residue is possible, the only options
are $S_4,S_{11}$ or $S_6,S_9$. The latter would give
$H_6H_8\ge1$ and $H_9H_{11}\ge1$. But $H_6 H_{11}=\sin a_8$
and $H_8H_9\le\sin a_8$, impossible.

In fact the pairs at 4 and 11 must be **original contacts**.
In the tests for 6 and 11 the required blockers are at slots
4 and 13, respectively. Neither direction has a replacement.
For clarity, the other long positions 8 and 9 are on the
respective targets' own lines, and cannot block. The short lists
above already exclude every distance-six replacement for these
targets and the middle pair cannot contact them either.

Write $d=a_5,e=a_8,f=a_{11}$. The equations are
$H_4 H_6=\cos d$ and $H_{11}H_{13}=\cos f$. Multiplying and
using $H_4H_9=\sin(d+e)$ and $H_8H_{13}=\sin(e+f)$ gives
$$
 H_8H_9=\sin e\,\frac{\sin(d+e)\sin(e+f)}{\cos d\cos f}
 <\sin e .
$$
The strict inequality uses $d+e+f<\pi/2$. So the spacing at
8 needs a contact using a replacement.

## The forced replacements give two common normals

Position 7 cannot be blocked from its own line. The outer
lists do not cover it, so $S_5$ or $S_7$ holds. This excludes
$S_{12}$, by Lemma 64.2 with $a_9=0$ in the first case and
the common residue in the second.

* Thus 14, with neither $S_{12}$ nor $S_{14}$, needs the
  mark at 6 and its mate pointing as 8. Indeed the middle pair
  at 7 cannot reach 14, and in the first row of the table a
  lower member at 5 **cannot** contact 14. Such a contact
  would force a strictly positive long pair at slots 14 and 1
  by the first calculation of §50, contrary to the failure of
  $S_{14}$.
* The mate at 8 now contacts 14 and cannot contact 9 in the
  same basis. Thus the strict sign at spacing 8 requires a
  replacement at 9. This forces the mark at 11. Its mate pointing
  as 9 must contact the **original** 8, since the two mates
  have height product above one. Indeed the two marked heights
  are smaller than $H_6,H_{11}$, whose product is $\sin e$.
* In the test for 8 the two marks and the middle pair have no
  available target there. Since $S_6$ is false, $S_8$ is needed,
  and again the blocking contact is direct. Slot 10 has no
  replacement and 6 is on the target's own line. This excludes
  $S_{13}$ by residue. Now position 0, with neither $S_{13}$
  nor $S_0$, requires the mate pointing as 9.

Thus that mate and the original 10 are both perpendicular to
8 and 0, since 10 and 0 are in one basis. Distinct rays in
dimension three cannot have two common normals. This proves
Proposition 64.3.

Finally if $h=0$ then both charged spacings require pairs of
two extras by §50. With the compulsory middle pair neither
charge can split. Proposition 64.3 gives the contradiction,
proving Theorem 64.1.

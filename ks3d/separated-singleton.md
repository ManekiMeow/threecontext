# Four triples with a separated singleton

Use the second row of [§61](four-triple-cuts.md), in **slots**
throughout. Thus $z=0$, the singletons are $0,1,8$, and the
triples end in $4,7,11,14$. Let $K_i=H_{i-2}H_i$ on these four
triples, so that $h$ counts the $K_i>1$.

**Theorem 62.1.** All four $K_i$ are at most one. Each of the two
charges uses a full mark in a separate pair of two extras. The two
remaining extras must be either mates of survivors or a pair on
a middle line.

## Height inequalities on the two charged cuts

Name the angular gaps at $0,1,4,7,8,11,14$ respectively
$A,B,C,D,E,F,G$. In this section write $[ABC]=\sin(A+B+C)$,
and likewise for other strings. By $H_i^2=F_{i-5}F_i/F_{i+5}$
of §57,

$$
\begin{aligned}
K_4^2 &=\frac{[C][GAB]^2[CDE]}{[DEF][F]}, &
K_7^2 &=\frac{[DE][ABC][DEF][C]}{[FG][GAB]},\\
K_{11}^2 &=\frac{[F][CDE][FGA][DE]}{[GAB][BC]}, &
K_{14}^2 &=\frac{[GAB]^2[DEF][F]}{[C][CDE]} .
\end{aligned}
$$

In particular $K_7 K_{14}<1$ since its square is
$[DE][ABC][DEF]^2[GAB][F]/([FG][CDE])$.
The nonpositive sign at 7 gives
$$
[GAB]^2\ge [DEF][C][EF][CD]/[D]^2,
$$
so $K_4^2\ge[C]^2[EF][CD][CDE]/([F][D]^2)>[C]^2$.
The contact at 0 gives
$$
[FG][BC]=[DE]^2[A]^2/([ABC][FGA])<[DE]^2.
$$
Thus $K_7^2>[C][ABC][BC]/[GAB]>[C]^4$.

Consequently **both** $K_4,K_7$ exceed $[C]^2$. A full mark
at 4 needs a lower ray of height $y$ with $yH_5\le[C]$.
If its mate were the survivor 2 then $H_5\le[C]H_2$, giving
$K_7\le[C]^2$ since $H_2H_7=[C]$. Likewise a full mark at 5
cannot have a survivor mate since $K_4>[C]^2$. Reflection
$j\mapsto1-j$ gives the same exclusions at the other cut.

## Two residues with few possible blockers

Every position outside the set $D$ of §48 needs an extra blocker
since $z=0$. In this paragraph $D$ denotes that set, independently
of the angle notation above. The two basis residues 2 and 4 consist
entirely of outer positions. Each needs **at least one** extra
blocker since only two non-neighbouring basis pairs involve that
residue. Each strictly positive opposite pair removes another
opportunity in each of its two residues, by Lemma 33.2 and §46.
The residues of the four opposite pairs are

| triple end | 4 | 7 | 11 | 14 |
|---|---|---|---|---|
| residues | $2,4$ | $0,2$ | $4,1$ | $2,4$ |

Thus if $h>0$ at least three of the six positions need extras.
Here is the list from §§46 and 49 for a pair containing a
**full** mark. We include the marked ray's permitted distance-six
target even if already in $D$.

| marked slot | possible targets outside $D$ |
|---|---|
| 4 | $8,11,13$ |
| 5 | $1,13,11$ |
| 11 | $0,3,5$ |
| 12 | $8,5,3$ |

None is in residues 2 or 4. A split charge at cut 4 can add only
one such target, in residue 4. Indeed the entire outer line of
the first triple omits both residues, and the second omits 2
by §47. Its pair can hit at most one position per basis. A split
at 11 similarly adds at most one, in residue 2.

Each split costs at least three extras. Two lower mates of
survivors cannot meet since their opposite originals are members
of a common basis, as in §47. The four triples are distinct, so
these costs add. Two splits would use all six extras and would
require $h>0$, since each split would need a lower mate of a
survivor. Their two targets cannot suffice. With one split,
one full mark and at most one spare, the split must again use a
survivor mate. For a split at 4 this forces $K_4>1$ or $K_7>1$,
so at least two positions of residue 2 need blockers. Only the
spare can supply them. Reflection excludes the other split.

## When one spare must cover both residues

Now the full marks leave two spares. A pair of spares on an
outer line omits at least one required residue, proving the
assertion on placement. If $h>0$, the two spares cannot be in
one pair, since they need at least three targets in two bases.
Thus each is a mate of a survivor, and at least one hits both
residues. This can only be the mate of a middle member, by the
outer omissions. Its two possible targets are four slots to
either side by §33. To hit both residues it must be the mate
of 3 or 13.

* For 3 the three consecutive angular positions in slots $14,3,7$
  are coplanar. The sign calculation of [§48](coplanar-windows.md)
  applied to the two ends leaves only $2,4$ as a possible
  nonnegative pair between their bases. Indeed adding five angular
  steps also adds five slots, and the calculation uses just
  these three coplanar rays, with six steps on either side
  spanning less than $\pi$.
* For 13 the analogous positions are $9,13,2$. Only $12,14$
  can be nonnegative.

If $K_4>1$ or $K_{14}>1$, four targets are needed. Both spares
must hit both residues, so the two coplanar triples would exclude
**every** nonnegative pair between these bases, a contradiction.

Otherwise by reflection suppose $K_7>1$. The only way a position
in residue 2 can belong to $D$ is via its pair of bases with
residue 4. At least one must, since the two spares together
can hit only two in that residue. The spare at 13 would therefore
force $K_{14}=1$, contrary to $K_7K_{14}<1$. The spare at 3
forces $K_4=1$ and covers 7, leaving **12** for the other spare.
No middle mate can cover it, since the middle slots are
$3,6,10,13$ and neither $12-4$ nor $12+4$ is among them modulo
15. An outer mate would have to come from the triple ending at
11 by the omissions. Its two possible survivor members are 9
and 11. Their mates can cover respectively only $5,13,2$ and
$3,7,0$ by §46. This is the final contradiction.

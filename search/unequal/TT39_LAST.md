# A 39-edge pair has at most eighteen squares

In the [39-edge setting](TT39_BOUND.md), one degree three and nine
degree fours per side, the number of squares is **between fifteen
and eighteen inclusive**. Both fields, arbitrary positive probabilities,
any dimension and any third size are covered, in every triangle-free
extension. The [lower endpoint](TT39_TWO.md) and [nonadjacent case](TT39_SEVEN.md)
leave only nineteen squares, $D=7$, with the two degree threes adjacent,
$t=1$.

## Adjusted inequality and partition

Use the expectation argument of [the nonadjacent proof](TT39_SEVEN.md),
now with
$$
41100 e+(333,-227,-14)P(333,-227,-14)^T
        +(0,282,110)P(0,282,110)^T\ge0
$$
for some side and omitted event $o$. As before replace the raw
omitted trace inequality by this inequality only.

Use all the [omitted profiles](TT39_BOUND.md) for $D=7,t=1$.
Let $x,y$ be the low row and column, and $\chi$ the indicator of the
three rows at $y$. Split each remaining group according to membership
in $\chi$. The high rows in $\chi$ meet $x$ and, if $o$ is in
$\chi$, cannot be disjoint from $o$. When $o=x$, any containing
list must be in $\chi$. This gives 227 profiles.

As in that proof $T=\sqrt M/4$ and $Y_l$ denotes $T^l$ summed between
groups. The identity
$$
32 T^2\mathbf1=3\mathbf1+2e_x-2\chi
$$
can now also be applied after multiplication by $T$ or $T^2$, since
$\chi$ is constant within each group. Apply the same grouped
moment tests and use $r_i\ge0$ on high rows of $\chi$.

## Additional counts

For any profiles left by the preceding inequalities, refine as follows.

1. For the two high rows in $\chi$, in group order, call their $r$
   values $a,b\in\{0,1,2\}$ and their mutual codegree $j\in\{1,2,3\}$.
   By [uniqueness of inclusion](ONE_STEP.md), at most one value
   can be two. Enforce the corresponding total $r$ values and
   exceptional counts against $x$ on each group in question. The sum
   of entries of $2M$ on the two high rows including the diagonal is
   $4+4j$.
2. Let $h\in\{1,2,3\}$ be the codegree of the two high columns incident
   to $x$. Then $d_x=a+b+h$. Indeed among the three columns at $x$
   the sum of the three codegrees minus two is $d_x$ by the
   [low-list count](TT39_HIGH.md) at $t=1$. The two codegrees involving
   $y$ contribute $2+a+b$, counting $x$ twice and all other incidences
   from the row side. Use $4(M^2)_{xx}=21+8d_x$.
3. At this stage the remaining cases have $d_x\le3$ and $o$ high.
   No row contains the low list. Indeed $r_i=2$ would require
   at least three disjoint partners of $x$ since $\sum_{i\ne x}r_i=-1$,
   giving $d_x\ge4$. Hence $d_x$ high rows have $r=-1$ and
   $d_x-1$ have $r=1$. Outside $\chi$ the corresponding counts are
   $d_x$ and $h-1$, respectively, after removing $a+b$ positive
   entries. Remove $o$ as well if outside $\chi$. Distribute both
   counts among the remaining groups outside $\chi$ subject to
   their sizes, fixing the sum of $r$ and the exceptional count
   against $x$ on each such group.
4. For the last four cases split these latter groups further by their
   $r$ values. Repeat the initial moment test with these group sizes,
   enforcing $16Y_2(x,i)=n_i r$ on each new subgroup of size $n_i$.
   The intermediate equalities in steps 1 and 2 can be dropped.

Run `python3 -B -S tt39_last.py` for the
[integer checks](tt39_last.py) of the [certificates](tt39_last.json.gz).
A null entry instructs the checker to pass to the next refinement,
where every allowed choice is checked. The residual bound remains
100. Optional regeneration uses `--generate`.

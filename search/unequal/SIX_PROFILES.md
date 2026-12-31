# The pair tables after the degree-six exclusions

[Generator](six_profiles.py) · [Independent filter](check_six_profiles.py) · [Previous tables](JOINT_SIX.md)

Assume a positive $(10,10,11)$ realization over either field and
a maximal triangle-free extension with all directed degrees at least
three. The following reduction is specific to these hypotheses.
It leaves the lower bound on the number of events unchanged.

## Pair rules

Start with the 4,022 ordered profiles of the [six model](JOINT_SIX.md).
There is at most [one six into either ten](SIX_INTO_TENS.md).
If two sixes point from the same ten to the eleven, the degrees
to the opposite ten are [both three](SIX_FOUR.md). For adjacent
events in opposite tens, at least one member of the eleven
[sees neither](SIX_INTO_ELEVEN.md#an-edge-between-the-tens-leaves-a-position-uncovered).
Together these three rules leave 3,938 profiles.

## A list check at each six

Put the event $x$ with a six in $A$, its six neighbors in $B$,
and use $Y=N_T(x)$, $U=B\setminus N_B(x)$ in the remaining
notation. For $y\in Y$ the sets $L_y=N_B(y)$ lie in $U$ by
triangle freedom, cover $U$ by maximality and are distinct by
merging. Only the following list systems are needed, up to relabeling.

* If $B$ is a ten then $|Y|=3$ by the [three-neighbor result](SIX_ACROSS.md).
  The three sets omit one distinct position each from the four-set $U$,
  except that when $T$ is the eleven one set can be full.
  For $A$ the eleven use the [two remaining partitions](SIX_COMMON.md).
* If $B$ is the eleven use [the six four-row types](SIX_INTO_ELEVEN.md)
  when $|Y|=4$. For $|Y|=3$ use all ten types of distinct sets
  of size three or four covering $U$, with at most one inclusion by
  [one-step uniqueness](ONE_STEP.md).

Given a second event $w$, try each allowed system with the following
necessary conditions, using only data in the ordered pair.

1. For $w\in A$ choose $R=N_B(w)\cap U$ of the indicated size.
   The number of $L_y$ disjoint from $R$ must equal
   $|Y\cap N_T(w)|$, by maximality.
2. For $w\in U$ the number of $L_y$ containing its position
   must equal $|Y\cap N_T(w)|$. When $A$ is the eleven the single
   position in all three sets sees at most four members of $A$,
   since it can see only the group $E$ in the two partitions.
   For $w\in B\setminus U$ no extra test is needed.
3. For $w\in Y$ check that a set has the required size. When
   $A$ is the eleven the reverse degree $d_A(w)$ is at most four
   by the same partitions.
4. For $w\in T\setminus Y$ choose $R=N_B(w)\cap U$ of the
   indicated size. Maximality gives $N_B(w)\setminus U\ne\varnothing$,
   since $w,x$ are nonadjacent. Count the sets $L_y\subseteq R$.
   For each of them $N_A(y)$ contains $N_A(w)\cup\{x\}$ by
   reverse inclusion. Thus at least $d_A(w)+1$ positions are needed.
   For two or more such sets, some list needs at least $d_A(w)+2$
   since equal $A$-lists are impossible.

In step 4 the cap on $d_A(y)$ is four if $A$ is the eleven,
five if $T$ is the eleven (the unique six into a ten is already at
$x$), and six otherwise. If $T$ is a ten, at most one of the nested
sets can have size $d_B(w)-1$, by one-step uniqueness. When $A,T$
are the tens there can be at most two nested sets, since three would
give a [complete three-by-four](THREE_BY_FOUR.md) on the forced
positions in $A$.

When $A,T$ are the tens and $d_A(w)=4$, two such sets would require
one five and one six in the reverse direction, by list distinctness
and uniqueness of the six into a ten. These two lists and $N_A(w)$
would be nested with sizes four, five and six, again violating one-step
uniqueness. Thus at most one is allowed in this case as well.

Use these tests at both marks. The tested sets only need to exist for
the indicated pair. No compatibility across pairs is assumed.

## Verification

Run `python3 -B -S six_profiles.py` and
`python3 -B -S check_six_profiles.py`. The two filters share the
starting pool. The second uses individual labeled sets, reconstructs
the five oriented families directly from the list sizes and allowed
four-row patterns, and checks all 4,022 decisions. The reduced pool
has **3,642 ordered profiles**. Up to the symmetries of the tables
there are 1,401 profiles, comprising 569 same-context pairs, 657
missing pairs and 175 edges. Requiring that every surviving degree
have an available partner of each necessary kind makes no further
change. A surviving profile need not occur in any graph.

## Two common neighbors of sixes toward the eleven

**Update.** The [overlap theorem](SIX_OVERLAP.md) now gives $c\le1$
even for $u=4$. The earlier numerical model below uses the original
weaker condition.

Take the tens $T,A$ and eleven $B$. Fix distinct $y,z\in T$ with
$m$ common neighbors in $A$. Let $u=|N_B(y)\cup N_B(z)|$ and
let $c$ count the common neighbors with six neighbors in $B$. Then
$$
c\le
\begin{cases}
\min(m,6-u)&u=4,5,\\
0&\text{otherwise}.
\end{cases}
$$
Indeed, the two distinct lists in $B$ have at least three members
each. A common neighbor counted by $c$ needs six positions outside
their union. For $u=5$ its list is determined, so there is at most
one by merging.

Suppose $u=4$ and there are three such neighbors. Each sees exactly
three in $T$ by [the repeated-six result](SIX_FOUR.md). Thus their
three lists in $T$ consist of $y,z$ and one distinct extra position
each. Their three lists in $B$ omit one distinct position each from
the same seven positions. Every pair differs by one exchange on both
sides. By [the simultaneous exchange result](ONE_STEP.md#incomparable-lists-differing-by-one-exchange)
both sides must add one distinct position to a common core. The
three lists in $B$ have only four common positions, a contradiction.

### Matrix inequality

For each degree of $y$, weight the real Gram matrix of
$$
\psi, f_y, S_A(y), S_B(y),P_B f_y, f_z
$$
by ten times the unused capacity in this inequality and sum over
ordered pairs $y,z$. Here $S$ denotes the list sum of state-weighted
vectors and $P_B$ projects onto their span in $B$. The same weighting
of the deficit $1-9p_i$ is nonnegative on each part of the partitions
$y,z,T\setminus\{y,z\}$, $N_A(y)$ and its complement in $A$,
and $N_B(y)$ and its complement in $B$.

For the capacity use a factor 90 on the table of distinct $T$ pairs.
For the subtraction use a factor 100 on edges $y,x$ to $A$ with
$d_B(x)=6$. Sum over $z\in N_T(x)\setminus\{y\}$. Entries
independent of $z$ get the factor $d_T(x)-1$. For any entry
involving the last column use the sum over that whole cell with
no extra factor, including on the diagonal by orthogonality.
Thus the two-root data suffice.

[Code](joint_five_cover.py) · [Verification](control_five_cover.py).
Run `python3 -B -S control_five_cover.py`. Two formal signed-flow
examples check all 258 entries and deficit sums, including multiplicity
two and both sizes of $N_T(x)$. They test the subtraction algebra on
triangle-free supports satisfying the stated capacities. They are
neither physical examples nor tests of all the minimality assumptions.
The control shares the table builder with
`python3 -B -S control_triples_two.py`.

## Using the unique partition in the eleven

When $A$ is the eleven use the [companion theorem](SIX_COMPANION.md).
This forces the other row containing $Y$ to have degrees
$(d_T,d_B)=(4,4),(4,3)$ or $(5,3)$. Each $y_i$ has degrees
$(d_A,d_B)=(4,3)$. The position in all three $B$-lists has
$d_A=3$ and the three other members of $U$ have $d_A\le4$.

For $w\in T\setminus Y$ write $r=|N_B(w)\cap U|$. If $r>0$
then $d_A(w)\le9-2r$. Indeed, if $w$ sees $b_*$, it misses
$x,x'$, all three of $E$ and $r-1$ disjoint pairs $D_i$,
leaving at most $8-2r$ positions. Otherwise it misses $x$,
the $r$ pairs and at least one member of $E$, since each $b_i$
sees at least one of $E$.

These conditions remove 40 more profiles. Both programs above
give **3,602 ordered profiles**, or 1,383 up to symmetry, of which
567 are same-context pairs, 642 are missing pairs and 174 are
edges. This checks local consequences of the partition. It does
not enforce the entire antichain conditional on the existence of $x$.

For each ordered pair of distinct $y_i,y_j$ in $Y$, count the
positions private to each row and common to both, in that order.
The counts are $(2,2,2)$ in $A$ and $(1,1,2)$ in $B$ by the
explicit lists in the companion theorem. In the
[seven-column subtraction](JOINT_TRIPLES_COVER.md) use only
this exact profile as the available pairs. The six ordered pairs
used by $x$ all occur here, and cannot be reused since there is
at most one six into either ten. Keep the Gram matrix and the
eight partition deficits on the unused pairs.

Run `python3 -B -S control_six_companion.py`. A formal signed flow
has six pairs used, two spare and additional pairs with the right
union size but wrong intersection size. Directly summing the two
spare pairs reproduces all 49 entries and eight slacks. This
tests the formula only, without requiring the example to satisfy
positivity or minimality.

## Joint test on the reduced tables

The [builder](joint_six_profile.py) keeps the
[witness model](JOINT_SIX.md) with its table replaced by the 3,602
profiles above. Add the following conditions before rounding.

* Let $I$ count all events with a six into a ten. Use $I$ and $1-I$
  as nonnegative weights on all available
  [root marks](JOINT_FIVE_MARKS.md#multiply-before-averaging).
  The earlier test counting sixes out of the eleven is retained.
* For $x$ in the eleven seeing six in $B$ and three in $T$,
  exactly one other row meets all of $Y=N_T(x)$ and exactly
  six other rows meet one member each. Impose both equations on
  all seven root marks. Exactly one member of $U$ meets all of $Y$.
  Impose this equation on all marks except the projection onto
  $B$. Each paired table uses a factor ten. For the
  [mass bound](FIVE_ROW.md#application-to-a-six-from-the-eleven)
  append $270r-100m_T\ge0$, where $r$ is the root indicator
  average and $m_T$ averages that indicator times $10p(Y)$.
  Include the exact seven-column subtraction above.
* Include the [capacity for sixes into the eleven](#two-common-neighbors-of-sixes-toward-the-eleven),
  the [walk identities](JOINT_WALK.md), the [endpoint balances and
  matrices](JOINT_ENDPOINT.md) with flags for degrees at least four,
  the [same-context test](JOINT_SAME.md) at threshold six, and the
  [smaller center test](JOINT_HUB.md#smaller-test-for-the-degree-two-solve).
  All tests use the same moment coordinates. The
  [signed matching extension](JOINT_SELECTED.md) uses level two with
  the same two degree flags.

Use the following commands to build the complete system, then to make
a proposal with a user-selected time limit in seconds. As for the
earlier sixes tests, a proposal only becomes an exclusion upon strict
integer verification on the full system.

```sh
python3 -B -S joint_six.py --lists
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --lists --threads 3 --sdp-seconds "$SECONDS_LIMIT" --save lists.npz --out lists.json.gz
```

For a certificate run
`python3 -B -S joint_six.py --lists --file lists.json.gz --compare`.
Use `python3 -B joint_trial.py lists lists.npz` for diagnostics.


The build has 49,382 coordinates, 13,592 equations, 88,762 scalar
inequalities and 8,158 Gram blocks. Before the first pilot only the build and controls had
been run for this version.

## Sparse form

The [projection and exchange basis](JOINT_SECTORS.md) keeps the
3,602 profiles and all label groups. The initial `--lists` pilot
stopped at the memory guard before the first iterate. The
`--sectors` version has 49,382 coordinates, 14,413 equations,
88,762 scalar inequalities and 8,161 Gram blocks. With the given
proposal settings the reported number of nonzeros in the system
matrix fell from 33,255,260 to 10,001,245 and in its triangular
factor from 1,109,662,479 to 1,049,775,940.

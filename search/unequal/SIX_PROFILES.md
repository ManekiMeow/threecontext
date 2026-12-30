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

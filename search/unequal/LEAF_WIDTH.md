# A singleton from a ten has reverse degree at most four

**Theorem.** In a positive $(10,10,11)$ realization over either field,
let $x$ belong to a ten $C$ and see only $b$ in $B$. Write $A$ for
the remaining context. Then
$$
2\le |N_C(b)|\le4,\qquad
|N_C(b)|=4\ \Longrightarrow\ 3\le |N_A(b)|\le |A|-7 .
$$
The dimension is unrestricted, and $B$ can be **either** the other ten
or the eleven. These restrictions hold on the actual support and in
every triangle-free extension retaining the singleton.

Thus in a maximal extension, if $b$ has reverse degree four, $x$ sees
seven or eight events of the eleven when $B$ is a ten. When $B$ is
the eleven, $b$ has exactly three neighbors in $A$, and $x$ sees
exactly seven in that ten. In the first direction the reverse-degree
bound itself was [already known](TT_LEAF_REVERSE.md).

## Reduction

Put $m=|B|$, $J=N_A(b)$, $H=A\setminus J$, $h=|H|$,
$S=N_C(b)\setminus\{x\}$, $n=|S|$, $R=C\setminus(\{x\}\cup S)$
and $D=B\setminus\{b\}$. Complete $x$ to $H$ and $b$ to every
row of $C$ missing $J$. Neither addition can create a triangle.
The completion leaves $J$ unchanged and can only increase the
reverse degree. Thus a bound on the completed degree, and an
implication at its maximum, prove the asserted results. Now every
row of $R$ meets $J$.

The [singleton bounds](../../exclusions/20-single-neighbour.md)
give $n\ge1$ and
$$
p_x\le T(1-T)/(1+15T)\le1/25,\qquad
T=\sum_{y\in S\cup\{x\}}p_y .
$$
The four-sector Bessel argument still holds after completion, since
the added terms at $b$ are zero overlaps. If $n\ge5$, then $T\ge5/9$
by the cap on $R$, giving $p_x\le5/189$ in contradiction to
[the probability floor](AUDIT_HIGH_FLOOR.md) $p_x>3/100>1/35$.
By [the onward bound](MIXED_HIGH_LEAF.md), $|J|\ge3$.
The $n+1$ rows through $b$ see only $H$, so
[strict expansion](SHIFTED_HALL.md) gives $h\ge n+2$.

* For $n=4$ [the earlier test](TT_LEAF.md) gives $p_x<3/100$
  for $m=10$, contradicting the same floor.
  For $m=11$ this leaves $h=6,7$.
* For $n=3$ we need to exclude $h=5,6$ for each $m$.

These six cases have integer contradictions. No restriction is assumed
on the occurrence of other low events.

## The six tests

Use [the pair and column model](TT_LEAF.md), including the two
additional projection tests there. The exact vector identities
and multiplicities are in [exclusion 51](../../exclusions/51-reverse-limit.md)
and [exclusion 63](../../exclusions/63-four-balanced.md).
The [implementation](leaf_width.py) uses the following parameters
and bounds.

* The two nonleaf row groups have sizes $n,9-n$. The four column
  groups $H,J,D,\{b\}$ have sizes $h,21-m-h,m-1,1$. Use $t_i=9p_i$.
  The fixed leaf satisfies $35t_x\ge9$. A cell of $k$ columns
  on a side of size $a$ has scaled mass between
  $\max(0,k+9-a)$ and $k$. On a ten use the additional lower bound
  $243k/1000$ by the same probability floor. For the individual
  columns use the upper bound $9/25$ at degree one toward $C$ and
  $45/53$ at degree two by [the simplex bound](SIMPLEX.md).
  The column degree is at least one, at most nine on the eleven
  and [at most seven on a ten](MIXED_HIGH_DOUBLE.md).
* All nonleaf rows have scaled deficit totaling $t_x\le9/25$,
  just as in the earlier model. Thus their $A$-degrees are at least
  two with at most two equal to two. Their $B$-degrees are
  [at least three](../../exclusions/45-leaf-edge.md), with
  [at least four](../../exclusions/47-leaf-nested.md) for members
  of $S$ **only imposed at $n=4$**. Every row of $S$ sees a proper
  subset of $H$, since otherwise its $A$-list equals that of $x$,
  allowing merger to a nine facing a ten. The bounds on private
  neighbors, $D$-unions, disjoint pairs, total degrees, hit and miss
  masses and the column sector inequalities from [the earlier
  model](TT_LEAF.md) apply unchanged. In particular every nonleaf
  row misses at least two on each side by the seven bound between
  tens and the [eight bound toward the eleven](MIXED_HIGH_LEAF.md).
  Applying strict expansion to its two mutually avoiding lists
  gives total degree at most ten.
* In the pair profiles the checker replaces both cell lower bounds
  and the $H,J$ group lower bounds when $m=11$, and removes the
  extra $S$ lower bound on $B$-degree at $n=3$. The vector equations
  are unchanged. The other column order requires no change to cell
  mass bounds.

Run `python3 -B -S leaf_width.py` to check the
[six certificates](leaf_width.json.gz). For an integer combination
of the rows with free equality weights, nonnegative scalar weights
and factored PSD weights, the residual constant plus $530$ times
the sum of the absolute remaining coefficients is strictly negative.
Indeed each column coordinate sums at most ten contributions and
each pair coordinate at most $6\cdot5$ contributions. Every count
per term is at most ten and each Gram entry has absolute value at
most nine by contraction and Cauchy. The coefficients used to clear
denominators do not scale the variables. Thus the bound 530 suffices.
Optional regeneration uses `python3 -B leaf_width.py --generate`.

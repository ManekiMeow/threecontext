# A singleton between tens with five neighbours in reverse

Take a positive $(10,10,11)$ realization over the reals or complexes
in any dimension. Write $C,B$ for the tens and $A$ for the eleven.
If $x\in C$ sees only $b$ in $B$, then
$$
2\le |N_C(b)|\le 5.
$$
**At reverse degree five, $b$ has exactly three neighbours in $A$
and $p_x<3/100$.** These claims hold in every triangle-free extension
in which $x$ still sees only $b$ in $B$. In particular, if this
extension is maximal, $x$ sees exactly eight events of $A$.
The [nine-row probability floor](AUDIT_HIGH_FLOOR.md) gives
$p_x>3/100$, excluding reverse degree five directly. The earlier
[further reflection inequality](TT_LEAF_REVERSE.md) is another route.

## Reduction

Use state-weighted vectors $f_i$ and put $[v,w]=9\operatorname{Re}(v^*w)$,
$t_i=[f_i,f_i]=9p_i$. Then $t_i\le1$, and $t_i>2431/10000$ on
either ten by the [nine-row reflection bound](TT_HIGH_STRICT.md).

Put $S=N_C(b)\setminus\{x\}$ and $R=C\setminus(\{x\}\cup S)$.
The singleton remains actual by positivity, so $S$ is nonempty by
[the reverse bound](../../exclusions/20-single-neighbour.md).
For $T=p_x+\sum_{y\in S}p_y$, the same argument gives
$$
p_x\le\frac{T(1-T)}{1+15T}\le\frac1{25}.
$$
Indeed the proof uses the four orthogonal sectors of $x,S,N_A(b)$
and the state remainder. The first three are still orthogonal in
the extension and their products against $b$ are unchanged by any
added zero overlaps. If $|S|\ge5$, the cap gives $T\ge5/9$ and
the first bound is at most $5/189$, contradicting the reflection floor.

Assume $|S|=4$, so $|R|=5$. Define
$$
J=N_A(b),\qquad H=A\setminus J,\qquad h=|H|,\qquad D=B\setminus\{b\}.
$$
Join $x$ to all of $H$, preserving triangle freedom since it sees
only $b$ in $B$. The five rows $\{x\}\cup S$ see only $H$, so
[strict expansion](SHIFTED_HALL.md) gives $h\ge6$. The
[onward degree bound](MIXED_HIGH_LEAF.md) gives $|J|\ge3$, so $h\le8$.
Every row of $R$ meets $J$, since otherwise it could be joined to
$b$ in violation of the reverse bound. Each row of $S$ sees a proper
subset of $H$, since identical lists with $x$ permit merging to a
nine facing a ten by [Proposition 3.13](../../exclusions/04-support-structure.md).

## The three tests

We exclude $h=6$, $h=7$, and $h=8$ with $100t_x\ge27$.
Use the [pair and column matrices of exclusion 51](../../exclusions/51-reverse-limit.md)
with **two groups** $S,R$ in all three tests. That note specifies the
vectors, cell masks, column projection identities and counting
multiplicities. We use only its construction. In particular its
equal-size theorem and its restrictions on individual degrees are
not assumed. Here are all changes and input bounds.

* The column groups $H,J,D,\{b\}$ have sizes $h,11-h,9,1$.
  Every column sees at least one row of $C$. Those in $A$ see at
  most nine since a neighbour in $B$ has a nonempty disjoint list
  in $C$. Those in $B$ see at most seven by the
  [two-ten degree bound](MIXED_HIGH_DOUBLE.md). A column of $H$
  is allowed to see $x$ alone.
* A cell with $m$ columns from $A$ has scaled mass between
  $\max(0,m-2)$ and $m$. In $B$ the lower bound is
  $\max(m-1,243m/1000)$. For degree one use $t\le9/25$
  and for degree two $t\le14/15$ by the
  [singleton and simplex bounds](SIMPLEX.md). For $k$ neighbours
  other than $x$, their combined scaled mass is at least $k-t_x$
  by the cap on the other nonleaf rows. This justifies exactly
  the sector inequality in §2 of exclusion 51 and the bounds
  on hit and miss masses in §5. In particular the weaker floor
  $3/44$ used there for $t_x$ is valid.
* The nine nonleaf rows have total deficit $\sum_{y\ne x}(1-t_y)=
  t_x\le9/25$. Thus each sees at least two columns of $A$, and at most
  two can see exactly two, since each such deficit exceeds $8/53$
  by the simplex bound. Their total number of contacts into $A$
  is at least 25. Each sees at least
  [three columns of $B$](../../exclusions/45-leaf-edge.md), and
  [at least four](../../exclusions/47-leaf-nested.md) for rows
  of $S$. A row's two lists have disjoint cross support. Both
  complementary sizes are at least two, using the degree bound
  between tens and the [eight bound into $A$](MIXED_HIGH_LEAF.md).
  Strict expansion therefore gives total degree at most $21-11=10$.
* Any distinct nonleaf rows $y,z$ have $t_y+t_z\ge2-t_x>8/5$.
  Thus each has a private column on each side by the
  [chain bound](CHAIN.md). Their $D$-lists together contain at
  least four columns by [triple expansion](../../exclusions/39-leaf-triples.md).
  If they have no common contact on either side then
  $9t_y+t_z\le9$, and likewise in reverse. Indeed
  $2(\Pi_A+\Pi_B)f_y-f_y$ has squared norm $t_y$, is orthogonal to
  $f_z$, and has product $3t_y$ against the state. Apply Cauchy
  after removing $f_z$ from the state.
* Use the two extra tests [of exclusion 63](../../exclusions/63-four-balanced.md)
  from its section on reflecting rows and contracting partners.
  They are Bessel on the rows after a common reflection and a
  Gram inequality for the contraction $\Pi_A-\Pi_B$. Neither
  requires a specified size for $J$.

## Integer checks

Run **python3 -B -S tt_leaf.py** in this directory. The
[checker](tt_leaf.py) rebuilds the tests and reads the
[three certificates](tt_leaf.json.gz). For each it verifies an integer
linear combination of equations, nonnegative rows with nonnegative
multipliers and Gram matrices with multipliers $LL^\top$.
Writing the resulting expression as $c+\sum_j r_j u_j$, all three
give $c+180\sum_j |r_j|<0$. This contradicts nonnegativity because
$|u_j|\le180$.

Indeed every coordinate of the column tables is a sum over at most
nine columns, with each summand bounded by nine in absolute value
by projection contraction, the mass cap and Cauchy. Every pair-class
coordinate is a sum over at most $\max(4\cdot5,4\cdot3,5\cdot4)=20$
ordered pairs. Its per-pair count is at most nine since no cell
straddles two groups. Each per-pair product is bounded by nine,
as all cell sums, weighted events and their projections have norm
at most three in the scaled convention. The integer scaling of the
aggregated Gram matrices affects only the coefficients.

# Two dense blocks between the tens are impossible

Assume a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension whose six directed
degrees lie in $\{3,4\}$. In the graph between the tens call one side
rows and the other columns. Neither of the following can occur,
in either orientation.

1. Four rows with distinct four-element lists contained in five columns.
2. The following block, including the displayed zeros, with the three
   $u$ rows and columns $b,c,x_1$ of degree four.
$$
\begin{array}{c|ccccc}
 & b&c&x_1&x_2&x_3\\\hline
 u_1&1&1&0&1&1\\
 u_2&1&1&1&0&1\\
 u_3&1&1&1&1&0\\
 w_b&1&0&1&1&0\\
 w_c&0&1&1&0&1
\end{array}
$$

Consequently the graph on pairs having three common neighbors in the
opposite ten, joining a row pair and a column pair when they form a
four-cycle, **has at most one cycle per connected component**.
This strengthens the [count of four-cycles](JOINT_SQUARES_FULL.md).
Indeed a vertex of degree three after pruning vertices of degree at
most one would give one of the two displayed configurations, by
[the incidence argument](JOINT_SQUARES_FULL.md#the-incidence-graph).
This deduction uses only that argument through the first case split.
Thus each remaining component is a cycle, and adding back the pruned
vertices creates no cycles. In particular $T\le N_3$ in the notation
of that note, even without adding the compensating cycles $U$.

## Inputs

Use the [bound of 35 edges](JOINT.md#at-most-35-edges-between-the-tens),
so each side has at most five vertices of degree four towards the other.
Lists towards the opposite ten are distinct, since identical lists
would give a merger to a [nine opposite a ten](../audit30/input/inputs.md).
In the arguments below $C$ denotes the eleven. For an event $v\in C$
the row and column lists form a zero rectangle. Maximality gives more.
A row belongs to the row list of $v$ exactly when it avoids every
column of the column list, and vice versa.

Call a pair of rows far if they have no common neighbor among the
columns or in $C$. Use the same definition for column pairs. The
following short version of the [far-pair argument](../../exclusions/21-far-pairs.md)
suffices. It also applies to the extended graph since adding edges
can only remove far pairs.

### A bound for bipartite families of far pairs

In either ten let $H$ be a bipartite graph consisting of far pairs,
with $m$ edges and maximum degree $h$. Then
$$
2m\le9+h,\qquad
h\le5\ \Longrightarrow\ m\le6,\qquad
h\le4\ \Longrightarrow\ m\le5 .
$$

Indeed, write $g_i$ for unit events with state coefficient
$\sqrt{p_i}$ and $P,Q$ for the two opposite context projections.
The vector $2(P+Q)g_i-g_i$ has norm one by triangle freedom, since
$Pg_i,Qg_i$ are orthogonal. Its state coefficient is $3\sqrt{p_i}$.
It is orthogonal to the unit events of all its far partners since
they share no support in either projection. Projection of the state
off those partners therefore gives
$$
\delta_i=1-9p_i\ge\sum_{j\sim_H i}p_j.
$$
In a ten the deficits $\delta_i$ sum to one. Substituting
$9p_j=1-\delta_j$ and summing gives
$2m\le9+\sum_i \deg_H(i)\delta_i\le9+h$.
Equality forces all nonisolated vertices to have degree $h$, because
their deficits are positive. Thus $h=5,m=7$ is impossible. So is
$h=3,m=6$, since a cubic bipartite graph needs at least three
vertices per nonempty side.

For $h=4,m=6$ take a vertex $x$ of degree four and write $c=p_x$.
The five other vertices outside its neighbor set and distinct from
$x$ have total mass at least $8c$, hence $c\le5/72$.
On $H-x$ put $w_i=\delta_i-c\,1_{i\sim_H x}$. These numbers are
nonnegative, sum to $5c$ and satisfy
$$
9w_i+\sum_{j\sim_{H-x}i} w_j\ge (1-c)\deg_{H-x}(i).
$$
For two disjoint remaining edges sum the four endpoint inequalities.
For a path weight its three inequalities by $8,7,8$ in order.
The disjoint bound is $5c\ge2(1-c)/5$ and the path bound is
$5c\ge30(1-c)/79$. Both imply $c\ge6/85>5/72$, a contradiction.

## Four rows on five columns

Let $X=\{u_1,u_2,u_3,u_4\}$ have lists
$P\setminus\{q_i\}$ in the columns $P=\{p,q_1,q_2,q_3,q_4\}$.
Write $R$ for the six other rows and $D$ for the five other columns.
Column $p$ has no outside contact and each $q_i$ has at most one.

An event of $C$ meeting both $X$ and $P$ meets just one of each,
$u_i,q_i$. Let $r$ count these events. The at least three neighbors
of $p$ in $C$ do not meet $X$, so $12\le r+4(8-r)$ by counting contacts
of $X$. Hence $r\le6$. At least two events of $C$ meet $X$ but miss
$P$, as one such event together with the $r$ could give at most ten
contacts.

Let $R_0$ consist of rows in $R$ missing $P$. No pair from
$X\times R_0$ has a common column. To see such a pair, an event of
$C$ must meet $P$, since the outside row already sees at least three
columns of $D$. That event must therefore see one $q_i$ and at least
two columns of $D$. Only one row of $R_0$ is possible, because its
column list must be exactly the three remaining columns of $D$.
Thus at least $4|R_0|-6$ pairs are far. For $|R_0|=3$ this gives
six at maximum far degree four, impossible. For $|R_0|\ge4$ even
$2m\le9+h$ fails. Therefore all four $q_i$ have outside contacts
$z_i$ and the four $z_i$ are distinct.

Now all columns of $P$ have degree four and those of $D$ have degree
three. For each of the 25 pairs in $P\times D$, a common row is
possible only for a pair $q_i,d$ with $z_i$ adjacent to $d$. At most
one $z_i$ has degree four, so there are at most $3+2+2+2=9$ such
pairs. Of the at least 16 other pairs, an event of $C$ can cover
at most one.

* For $p,d$ it must use three rows of $R$ avoiding the three neighbors
  of $d$. Those three rows determine $d$ by distinctness of the lists.
* For $q_i,d$ with no common row it must avoid four distinct rows of
  $R$, namely $z_i$ and the three neighbors of $d$. It must use both
  remaining rows and $u_i$. Thus $q_i$ is the only column in $P$
  it can see. Its two outside rows and $z_i$ again determine $d$.

The two kinds of witnesses cannot coincide. At most nine events of $C$
meet $P$, leaving at least seven far pairs between $P$ and $D$.
This contradicts the bipartite bound at maximum degree at most five.

## The second block

Call the displayed rows $Q$, the displayed columns $P$, and their
complements $R,D$ respectively. Write
$$
X=\{u_1,u_2,u_3\},\qquad Y=\{b,c,x_1\},\qquad
R_0=\{r\in R:N(r)\cap P=\varnothing\}.
$$
Define $D_0$ symmetrically. In this part $N$ always denotes neighbors
in the opposite ten. The two sides of the block have the same form
after transposition and relabeling, with $X,Y$ interchanged. In fact
the zeros in the displayed block form the isolated edge $u_1x_1$
and the two paths $u_2,x_2,w_c,b$ and $u_3,x_3,w_b,c$.

### Exterior contacts

Each event of $C$ meeting $X$ is of one of two kinds.

* A **pure** event for $X$ sees no column in $P$. It sees all of $X$
  by maximality, since the rows in $X$ see only columns in $P$.
* A **single** event for $X$ sees precisely one row $u_i$ of $X$
  and precisely the column $x_i$ of $P$. This follows from the
  displayed lists.

Let $n_X$ count events meeting $X$ and $p_X$ count the pure ones.
The columns $b,c$ see all of $X$. Their lists in $C$ are distinct
since maximality determines their row lists from them. They therefore
use at least four events of $C$ outside the $n_X$. Consequently
$$
n_X\le7,\qquad n_X+2p_X\ge9.
$$
There are at most six singles. Since at most two rows of $R$ see
$P$, we have $|R_0|\ge3$. A pair in $X\times R_0$ can be covered in
$C$ only by a single, since at least three columns of $D$ already
see its outside row. Each single covers at most one such pair.
Indeed it must use at least two columns of $D$, which determine
the outside row's full list if that row lies in $R_0$. Thus at least
$3|R_0|-6$ pairs are far. The bipartite bound rules out $|R_0|=4$
or $5$, giving $|R_0|=3$. The transposed argument gives $|D_0|=3$.

Hence $x_2,x_3$ see distinct exterior rows $r_2,r_3$ respectively,
and $w_b,w_c$ see distinct exterior columns $d_b,d_c$. All displayed
vertices have degree four and all exterior vertices degree three.
In particular $r_i$ sees a pair $L_i$ in $D$ besides $x_i$, and
$d_b,d_c$ each see a pair in $R$.

### The number of events meeting each triple

There are now eleven pairs in $X\times R$ with no common column.
They are the nine from $X\times R_0$ and $u_2,r_2$ and $u_3,r_3$.
Each single can cover at most one, since it cannot cover the last
two. Each pure event can cover at most one of the last two, since
it already sees three rows, and cannot cover any of the nine.
The maximum degree of this graph of eleven pairs is four, so at
most five of them are far. Thus $n_X\ge6$. If $n_X=6$, each active
event covers a different pair. Then $p_X\ge2$ by the contact count
above and $p_X\le2$ because only the two extra pairs are available
to pure events. In particular every single sees a row of $R_0$.

Similarly $6\le n_Y\le7$. If $n_X=7$ then $b,c$ have four neighbors
in $C$ in union. Neither list contains the other since containment
would reverse on their row lists by maximality. Thus each has three
neighbors and they share two. These shared events see none of $Q$
because the row lists of $b,c$ cover $Q$. Maximality makes them
pure for $Y$, and conversely every pure event for $Y$ sees $b,c$.
Hence $p_Y=2$ and
$$
n_Y+2p_Y \le 3+3+4,\qquad n_Y\le6.
$$
After transposition if necessary we may take $n_X=6$.

### The unique event meeting both triples

The two pure events for $X$ must cover $u_i,r_i$ for $i=2,3$.
The corresponding row and column lists are exactly
$$
X\cup\{r_i\},\qquad D\setminus L_i .
$$
Indeed $|L_i|=2$, so only the three columns shown are available.
Both $d_b,d_c$ must occur among these columns, otherwise $w_b$ or
$w_c$ would also be forced into the row list by maximality.
Thus $L_2,L_3$ are pairs in $D_0$. They are distinct since equal
pairs would force both $r_2,r_3$ into each such row list.
Their common column, say $a$, sees $r_2,r_3$ and just one row
$r\in R_0$.

Any event meeting both $X,Y$ must see $u_1,x_1$. There is at least
one because this edge is missing. Such an event is single for $X$,
so sees a row $r'\in R_0$. Its column list must be $x_1$ and the
two columns of $D$ avoided by $r'$. It must have at least two rows
in $R$ since $x_1$ sees all of $Q$ except $u_1$. At most one of
these is in $R_0$, so at least one is an $r_i$. This requires
$L_i\subseteq N(r')$, and hence $r'=r$ since $a\in L_i$.
Two such events would cover the same pair $u_1,r$, impossible at
$n_X=6$. Denote the unique event by $v$.

Now $6+n_Y-1\le11$ forces $n_Y=6$. All eleven events meet at
least one of the triples. Applying the same reasoning on the other
side, the lists of $v$ have the form
$$
\{u_1,r,r_i\},\qquad \{x_1,d,d_j\}
$$
where $i\in\{2,3\}$, $d\in D_0$ and $j\in\{b,c\}$.
In particular $L_i\subseteq N(r)$.

### The outside row has at most two neighbors in the eleven

Row $r_i$ already sees four events of $C$. These are $v$, its own
pure event for $X$, and both pure events for $Y$. The latter include
$r_2,r_3$ by the transposed argument that both $d_b,d_c$ occur in
each pure event for $X$. Column $d_j$ likewise sees four events.
Neither can have any further contacts in $C$.

Consider $r$. It sees no pure event for $X$. It sees at most one
pure event for $Y$ because its list in $D$ is the complement of
$\{d,d_j\}$, so it sees the other column of $\{d_b,d_c\}$.
It cannot see a single for $X$ other than $v$, since such a single
must again use $d_j$.

Finally suppose a single for $Y$ other than $v$ sees $r$. It sees
some $d'\in D_0$ since $n_Y=6$. It sees just one row of $Q$ by the
definition of single for $Y$, and must therefore see the two rows
$R\setminus N(d')$. Row $r_i$ cannot be among them as its four
contacts are already used. Hence $d'\in L_i\subseteq N(r)$, contrary
to the event seeing both $r$ and $d'$. Thus $r$ sees at most two
events of $C$, contradicting the degree assumption.

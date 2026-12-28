# At least as many pairs with two common neighbors as with three

Consider a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with every directed
degree three or four. As in the [general count](JOINT_SQUARES.md), let
$N_j$ count unordered pairs **in both tens combined** having exactly
$j$ common neighbors in the opposite ten. Then
$$
N_2\ \ge\ N_3.
$$
Equivalently, if $S$ counts four-cycles between the tens, then
$S\ge2N_3$. The count $N_3$ includes pairs with any number of common
neighbors in the eleven.

## Inputs and notation

Use the tens as rows and columns. Unless stated otherwise, degrees,
lists and common neighbors below refer only to this bipartite graph.
Call an individual vertex high if it has degree four. Since the edge
count is $30+k$, there are $k$ high vertices on each side.

* We have $k\le5$ by the [integer bound on the number of edges](JOINT.md#at-most-35-edges-between-the-tens).
* Lists on one side are distinct, since a merger would give a
  [nine opposite a ten](../audit30/input/inputs.md). On each side
  [at most one pair](ONE_STEP.md) has a triple contained in a four-set.
* There is [no complete three-by-three block](THREE_BY_THREE.md).
  [Strict expansion](SHIFTED_HALL.md) requires five rows to see at
  least six columns and conversely.
* Each missing row-column edge has a common neighbor in the eleven,
  by maximality. The neighbor lists of that witness in the two tens
  form a zero rectangle with at least three rows and three columns.

The argument below uses the last input only in the final case.

## The incidence graph

Call pairs contributing to $N_3$ heavy, those contributing to $N_2$
light. Every four-cycle consists of a row pair and a column pair.
Each heavy pair occurs in three cycles and each light pair in one.
Write $T$ for the number of cycles with both pairs heavy and $U$
for those with both pairs light. Then
$$
2S=N_2+3N_3,\qquad S=3N_3-T+U.
$$
It suffices to prove $T-N_3\le U$.

Consider the bipartite graph on the $N_3$ heavy pairs with one edge
for each cycle counted by $T$. It has maximum degree three. Repeatedly
delete vertices of degree zero or one. The number of edges minus the
number of vertices never decreases. If the remainder has no vertex
of degree three, this already gives $T\le N_3$.

Otherwise, after transposition if necessary, take a column pair
$\{b,c\}$ of degree three in the remainder. Let $u_1,u_2,u_3$ be its
common rows. Each pair of them is heavy. Write $x_i$ for the third
column common to the pair omitting $u_i$. The $x_i$ are distinct,
since a repeated column would make a complete three-by-three block
with $b,c$. This determines the full row lists
$$
N(u_i)=\{b,c,x_1,x_2,x_3\}\setminus\{x_i\}.
$$
Each of $b,c$ can see one further row, denoted $w_b,w_c$ respectively
when present. If both exist they are distinct.

For each $x_i$ at least one of $\{b,x_i\},\{c,x_i\}$ survives in
the remainder. Indeed these are the two possible continuations from
the row pair omitting $u_i$. If $\{b,x_i\}$ survives then $w_b$ exists
and sees $x_i$. Also $w_b$ must see another $x_j$. Its pair with one
of the two corresponding $u$ rows must be heavy for a continuation
from $\{b,x_i\}$, and it misses $c$. The argument for $c$ is identical.

If either private row sees all three $x$ columns, it and the three
$u$ rows have lists that are four distinct four-subsets of the same
five columns. We treat that configuration below. Otherwise both private
rows exist and each sees two $x$ columns, with one column in common.

## Two contacts each

Relabel so $w_b$ sees $x_1,x_2$ and $w_c$ sees $x_1,x_3$. Display
the five rows $u_1,u_2,u_3,w_b,w_c$ and five columns $b,c,x_1,x_2,x_3$.
The block has 18 edges. The three $u$ rows and $b,c,x_1$ are saturated.
Each of the other two rows and two columns has three displayed contacts
and at most one outside.

If $w_b$ has degree three its list lies in $N(u_3)$, and if $w_c$
has degree three its list lies in $N(u_2)$. At most one can have
degree three. Likewise a degree-three $x_2$ or $x_3$ gives an inclusion
in $b$ or $c$, respectively. Thus on each side at least four displayed
vertices are high. On a side with only four displayed high vertices
the sole inclusion has already been used and at most one high vertex
remains outside. If all five are high none remains outside. Hence no
outside pair is heavy.

An outside row can touch only $x_2,x_3$ among the displayed columns,
so shares at most two with any $u_i$. With $w_b$ or $w_c$ it shares
at most one displayed column and at most one outside. The transpose
argument uses $w_b,w_c$ as the only possible contacts of an outside
column among the displayed rows. Also $w_b,w_c$ share at most $x_1$
and one outside column, and $x_2,x_3$ share at most $u_1$ and one
outside row.

Thus the heavy row pairs are the three pairs of $u$ rows and
$\{u_3,w_b\},\{u_2,w_c\}$. The heavy column pairs are
$$
\{b,c\},\ \{b,x_1\},\ \{c,x_1\},\ \{b,x_2\},\ \{c,x_3\}.
$$
The pair $\{u_2,u_3\}$ contributes three edges to $T$ and each of the
other four heavy row pairs contributes two. Hence $T-N_3=11-10=1$.

The outside five-by-five block contains at least 13 edges. For $k=4$
there is just one edge going out of the displayed block in each
direction, leaving $34-18-2=14$. For $k=5$ at most four edges go out,
leaving at least $35-18-4=13$. Therefore pairs of columns in the
outside block have at least $3\binom32+2\binom22=11$ common-row
incidences by convexity. There are only ten pairs, giving a four-cycle.
Both pairs in this cycle are light, so $U\ge1$.

## Four rows on five columns

Now let $u_1,\ldots,u_4$ have lists
$$
N(u_i)=P\setminus\{q_i\},\qquad P=\{p,q_1,q_2,q_3,q_4\}.
$$
Write $R$ for the other six rows and $D$ for the five columns outside
$P$. Column $p$ is saturated. Each $q_i$ has at most one contact in
$R$. At most one $q_i$ can have no such contact, since it would give
an inclusion in $p$. Let $s$ count the $q_i$ with a contact in $R$.
Thus $s=3,4$ and $1+s\le k\le5$. The edge count in $R\times D$ is
$$
e=30+k-16-s=14+k-s.
$$
It is 15 for $(k,s)=(4,3),(5,4)$ and 16 for $(5,3)$.

No column pair in $D$ is heavy. There is at most one high column
there, and if there is one then $s=3$ so the inclusion in $p$ is
already used. No column pair across $P,D$ is heavy either, since a
column of $P$ has at most one contact in $R$ and a column of $D$ has
all contacts in $R$. Inside $P$ the heavy pairs are the four
$\{p,q_i\}$ and the $v$ pairs $\{q_i,q_j\}$ sharing a contact in $R$.
Each $\{p,q_i\}$ contributes three edges to $T$, since all six pairs
of $u$ rows are heavy.

Every row in $R$ touches $D$ by strict expansion on that row and the
four $u$ rows. Thus each sees at most three columns of $P$. Distinct
rows of $R$ have disjoint lists inside $P$, so their common columns
all lie in $D$.

### At most two contacts in $P$ per outside row

No pair of a $u$ row and an outside row is heavy, since the $u$ row
sees only $P$. In particular two distinct outside rows seeing two
$q$ columns each still give no such heavy pair. A pair
$\{q_i,q_j\}$ sharing an outside contact has as common rows that
contact and two $u$ rows. Exactly one of the three row pairs is
heavy. Therefore $T=12+v$.

There is at most one heavy pair in $R$ because there is at most one
high row in $R$ and an inclusion is unique. Write $\epsilon$ for
its count. Then $N_3=10+v+\epsilon$, so we need $U\ge2-\epsilon$.

If $\epsilon=0$, all four-cycles in $R\times D$ contribute to $U$.
The 15 or more edges give at least $3\binom32+3\binom22=12$ incidences
of a row with a pair of columns. Since $D$ has ten pairs, there are
at least two cycles, using $\binom m2\ge m-1$ for each common count $m$.

If $\epsilon=1$, let $h,l$ form the heavy pair with $h$ high. Their
lists inside $D$ are $H,L$ with $L\subseteq H$ and $|L|=3$. We
need a cycle in $R\times D$ avoiding this **pair**. If $|H|=4$,
the columns of $H$ have at least twelve contacts, seven of them
in $h,l$. One of the four other rows sees at least two of $H$,
giving a cycle with $h$. If $|H|=3$, the two columns in $D\setminus H$
each see at least three of those four other rows, so have two common
rows. In both cases the cycle contributes to $U$.

### Three contacts in $P$ on one outside row

Let $z$ see $q_1,q_2,q_3$. It has a contact in $D$, so is high and
$k=5$. The remaining five rows have degree three. The only extra
heavy row pair is $\{z,u_4\}$, since $z$ sees only one member of $D$
and at most one $q$ contact remains available to other outside rows.
Here $v=3$, and a pair among $q_1,q_2,q_3$ has common rows $z,u_4$
and one other $u$ row. These give two heavy pairs. Consequently
$$
T=12+2\cdot3=18,\qquad N_3=7+7=14.
$$
All cycles inside $R\times D$ contribute to $U$.

For $s=3$, the five rows other than $z$ in $R$ see three columns
of $D$ each. They give 15 incidences with the ten column pairs,
hence at least five cycles.

For $s=4$, one of these rows, say $w$, touches $q_4$ and two columns
of $D$. The other four see distinct triples in $D$. These four rows
give at least three cycles. Indeed their twelve contacts on five
columns yield at least $2\binom32+3\binom22=9$ common-column incidences
over six row pairs.

Finally the missing edge $u_1,q_1$ has a witness in the eleven.
Besides $u_1,q_1$ its two lists must include at least two rows in
$R\setminus\{z\}$ and two columns of $D$, because $q_1$ sees the
other three $u$ rows and $z$, while $u_1$ sees the other four
columns of $P$. These two rows avoid the same two columns of $D$.
They cannot both see distinct triples in $D$. Thus one is $w$ and
the other sees a triple containing both contacts of $w$ in $D$.
This gives a fourth cycle, distinct from those among the four triples.
Hence $U\ge4$ as needed, completing the proof.

[Two dense blocks are impossible](JOINT_SQUARES_DENSE.md). Thus the graph on pairs with three common neighbors, joining opposite pairs when they form a four-cycle, has at most one cycle per connected component.

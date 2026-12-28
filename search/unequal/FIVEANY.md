# At most four low rows from a ten to any other context

In a three-context GHZ realization with a positive ten $C$ and a column context $A$ of
arbitrary size, **at most four rows of $C$ see at most two columns of $A$**.
This holds for every size of the third context $B$, in any real or complex
dimension and in every triangle-free extension. In particular there are
at least 26 edges between $C$ and $A$.

A singleton has probability at most $1/25$ by Proposition 3.83.
The [simplex inequality](SIMPLEX.md) then leaves room for at most two
degree-two rows. There is at most one singleton since $2(1-9/25)>1$.
Thus the edge floor holds in that case as well.

Otherwise assume five rows $D$ of degree two. Their possible forests
on $A$ are exactly the three candidates in the
[small-mask reduction](ROWCAPS.md). We use the idea of
[Theorem 3.93ad](../../exclusions/56-five-low.md), adding a second
maximum row where necessary. Choose $w$ of maximum mass among the
remaining five rows. Put $q=\sum_{i\in D}p_i$. Then
$$
q+5p_w\ge1,\qquad
p_w\ge(1-5Q)/5>Q,\qquad Q=2209/23425.
$$
Hence $w$ has degree at least three, with no assumption that $D$ contains
every low row.

## Gram conditions

For displayed rows and columns use the Gram matrix from the
[forest proof](../../exclusions/37-forest.md) without the factor of nine.
Its vectors are $\psi$, and $f_i,P_i,T_i$ at each displayed event, where
$P_i=\Pi_B f_i$ and $T_i$ projects the weighted vector $f_i$ to the opposite
context among $A,C$. Projections use the original field. Take real parts
afterwards.

* All three vectors at a vertex pair with the state to $p_i\le1/9$.
  The $f_i$ in one context are orthogonal. Across sides a noncontact
  kills $(f_i,f_j)$ and a contact kills $(P_i,P_j)$ by triangle freedom.
  A flexible contact leaves both free.
* $(f_i,P_j)=(P_i,P_j)$ and $(P_i,T_i)=0$. Across sides
  $(f_i,T_j)=(f_i,f_j)$. Within one side $(f_i,T_j)=(T_i,T_j)$.
  Two rows with disjoint possible supports in $A$ have orthogonal
  $T$ vectors.
* For every row whose neighbourhood is fully displayed, sum its
  products with all displayed column vectors $f_j$ to $p_i$.
  With $m$ displayed rows, impose
  $$
  (m-1)-(7+m)\sum_{i}p_i+8\sum_{i\ne j}(P_i,T_j)\le0,
  $$
  the sums being over displayed rows. Indeed, writing $R$ for the sum of
  the undisplayed rows, the left side equals
  $8(\Pi_B R,\Pi_A R)-(9-m)\|R\|^2$. The vectors
  $2(P_i+T_i)-f_i$ on undisplayed rows have squared norms $p_i$, so
  Cauchy applied to their sum gives this sign.

## Covering all contact patterns

List the $n$ columns of the forest in component order, two-edge paths
first. Number columns from zero. The initial test uses six rows $D,w$
and these $n$ columns, with row equations only for $D$.

If $w$ meets a whole pair, choose one such pair. Only the two contacts
in this pair are required, all others are flexible. There are at most
two choices up to symmetry, an edge in a path or an isolated edge.
Otherwise the contacts of $w$ on a two-edge path have binary code
$0,1,2,5$ up to reversal, and on an isolated pair $0,1$. Sort equal
components by code. Keep all masks on the listed columns. No restriction
on the number of unlisted neighbours is imposed.

For all except the following two masks this test suffices.

* On $221$, mask 69 means $w$ sees columns $0,2,6$ among the first eight.
* On $2111$, mask 168 means $w$ sees columns $3,5,7$ among the first nine.

For either mask, mark a largest remaining row $v$ after removing $D,w$.
Use
$$
p_w\ge p_v,\qquad q+p_w+4p_v\ge1.
$$
The first path has either both ends or neither end in the contacts of $w$,
so its reversal still acts. Up to reversal the first path code of $v$ is
$0,1,2,3,5,7$. For $221$ all contacts beyond the first path are flexible.
For $2111$ do the same except on codes 0 and 5, where we also fix the
two bits of $v$ on columns 3 and 4 in all four ways. All remaining
contacts are flexible. The seven-row tests use **only** the original
$n$ columns and the five row equations for $D$. Even if $w$ and $v$
are disjoint there, their $T$ vectors are allowed a free inner product
because they can share unlisted neighbours.

## Checking

[The checker](fiveany.py) reconstructs the tests above, reusing
`verify_five_low.equations(code, mask, -1)` for the initial test only.
That choice uses the source size ten, without any condition on the
target size. [The data](fiveany.json.gz) give integer multipliers and
Gram factors. Every variable has modulus at most one. As in the
[small-mask test](ROWCAPS.md), each weighted sum is nonnegative by
construction while its constant plus the sum of absolute nonconstant
coefficients is strictly negative. Run both `rowcaps.py` and `fiveany.py`
to check the proof with integer arithmetic.

# Only one row of a ten can miss three in either direction

**Theorem.** In any positive $(10,10,11)$ three-context GHZ realization,
let $A,T$ be the tens and $B$ the eleven. In $A$ at most one event
can have $d_T\ge7$ **or** $d_B\ge8$, counting the union of the two
conditions. This holds in every dimension over either field and
in every triangle-free extension.

The [degree-seven](MIXED_HIGH_DOUBLE.md) and
[degree-eight](MIXED_HIGH_LEAF.md) bounds already say every event
of $A$ misses at least three in each direction. Thus the new result
requires at least nine events of $A$ to miss at least four in
**both** directions.

## Two short lists

Pass to a maximal triangle-free extension. The two cases of high
degrees in the same direction are excluded by
[the two-sevens theorem](TWO_SEVENS.md) and
[the two-step pair bound](MIXED_HIGH.md). Suppose therefore that
$x,y\in A$ are distinct with $d_T(x)=7$, $d_B(y)=8$.
Put
$$
X=N_B(x),\quad U=T\setminus N_T(x),\qquad
Y=N_T(y),\quad V=B\setminus N_B(y).
$$
By maximality $U=N_T(X)$ and $V=N_B(Y)$. Both $U,V$ have three
elements. By [expansion](SHIFTED_HALL.md), $k=|X|\le3$ and
$l=|Y|\le2$. The [two-step mass bound](MIXED_HIGH.md)
gives $p_y<1/16$, strengthened to $p_y<191/5000$ at $l=1$.
Thus $k\ne1$, since the [leaf bound](../audit30/input/inputs.md)
would give $p_x+p_y\le1/25+1/16<1/9$. Also $p_x\le2/27$
by the [sector bound](TWO_SEVENS.md#seventeen-possibilities-for-two-rows).

Write $a=|Y\cap U|$, $b=|X\cap V|$. Both are nonzero exactly when
there is an edge between $X,Y$. For each of the four pairs
$(k,l)\in\{2,3\}\times\{1,2\}$ use $(a,b)=(0,0)$ and all
$1\le a\le l$, $1\le b\le k$. This gives 19 patterns.

## Sixteen tests by group sizes

Group $A$ into $x,y$ and their remainder. Group $B,T$ by contacts
with $x,y$ in mask order neither, only $x$, only $y$, both.
The sizes are
$$
B:\ (3-b,b,8-k+b,k-b),\qquad
T:\ (3-a,7-l+a,a,l-a).
$$
Use the [group projection Gram and trace inequalities](PAIR_FIVE.md)
with the stated bounds on $p_x,p_y$. This suffices for all patterns
except
$$
(k,l,a,b)=(2,2,0,0),(3,2,0,0),(2,2,1,1).
$$

## The three patterns needing contact lists

Number $U,V$ separately by $0,1,2$ and use binary masks on the three
columns. The lists of members of $X$ on $U$ are nonempty and cover
$U$. They are distinct since merging equal lists would give
[a 30-event realization](../audit30/README.md).
At least one is a nonsingleton by
[the non-singleton-cover theorem](NO_SINGLETON_COVER.md).
Similarly $Y$ has two distinct lists in $V$, since merging in a ten
would give [a nine opposite a ten](../audit30/input/inputs.md).
If a list from $Y$ is a singleton, the other has size three by
[Theorem 3.93w](../../exclusions/45-leaf-edge.md).

* For $a=b=0$ the two list families can be relabelled independently.
  Sort the masks and minimize under the six column permutations
  on each side. There are four families for $X$ at $k=2$ and eight
  at $k=3$. For $Y$ there are three, namely $(1,7),(3,5),(3,7)$.
  This gives 36 tests.
* For $a=b=1$ let the shared members of $X,V$ and $Y,U$ each
  have column number 0. They must be adjacent. Thus the first
  member of each list family sees column 0, the second misses it.
  Up to exchanging 1 and 2, the masks for $X$ are
  $(1,6),(3,4),(3,6),(7,2),(7,6)$. Only the last three work for $Y$.
  This gives 15 tests.

Use the [marked projection test](MIXED_HIGH_BUDGET.md#certificate-details)
on $x,y,B$ marks in $V\cup X$ and $T$ marks in $U\cup Y$.
The two short lists and all lists on them are closed. The marked
contacts of $x,y$ on their long sides are determined by $U,V$.
Other cross pairs are optional except where triangle freedom
forbids them. The [reflection floor](TT_HIGH_STRICT.md)
$27/1000$ is imposed only in the two tens.

## Verification

Run **python3 -B -S mixed_high_pair.py** to
[check](mixed_high_pair.py) the [67 integer contradictions](mixed_high_pair.json.gz).
Each integer combination of nonnegative terms, equations and
factored PSD contributions has constant plus ten times the sum
of absolute nonconstant coefficients strictly negative. Every
variable is bounded by ten in absolute value, since all known
group sizes in the trace test are at most ten and remaining
entries are products of vectors of norm at most one.
Optional regeneration uses **python3 -B mixed_high_pair.py --generate**.

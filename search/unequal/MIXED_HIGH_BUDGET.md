# Four units of degree above six in the eleven

**Theorem.** In any positive $(10,10,11)$ three-context GHZ realization,
write $A$ for the eleven and $B,T$ for the tens. Put
$h_x=\max(d_B(x),d_T(x))$ on $A$. In every triangle-free extension,
$$
\sum_{x\in A}(h_x-6)_+\le4,\qquad
\sum_{x\in A}(h_x-7)_+\le2.
$$
This holds over either field in any dimension, without a uniformity
assumption. In particular any two such maxima sum to at most 16,
and any three sum to at most 22, even with directions chosen separately.

## Reduction to three patterns

We may add edges to reach maximality, since this can only increase
the left sides. For a high event oriented towards $B$ we use its
short list $Y=N_T(x)$. The union of the $B$ lists on $Y$ is exactly
$B\setminus N_B(x)$ by maximality. It is nonempty, so $h_x\le9$.
[Expansion](SHIFTED_HALL.md) implies that a nine or eight has a
singleton short list. A seven has one or two short-list members.

For any pair $x,y$ of the eleven,
$$
p_x+p_y>27/1000.
$$
Indeed, the [strict reflection estimate](TT_HIGH_STRICT.md)
applies to the nine other rows opposite a ten. The same
[concavity argument](MIXED_HIGH_DOUBLE.md#concentration-from-the-reflection-bound)
with $X=p_x+p_y$ shows that if $X\le553/20000$, some one of the
other nine has mass below $9/100$. Also, any three members of the
eleven have total mass at least $1/9$ by the cap on the other eight.

Use the [two-step bounds](MIXED_HIGH.md). A nine, eight or seven
has mass strictly below $1/120,59/2000,1/16$, respectively.
Two nines therefore violate the pair bound. The total deficit
$\sum_x(1-9p_x)=2$ excludes five events of degree at least seven,
an eight together with three sevens, or three eights. Indeed a seven
costs more than $7/16$ in deficit and an eight more than $1469/2000$.
It remains to exclude
$$
(9,8),\qquad (9,7,7),\qquad (8,8,7).
$$

For a seven with two short-list members the possible $B$ lists
on columns numbered 0,1,2 are
$$
\begin{array}{c|c|c}
\text{masks}&\text{first list}&\text{second list}\\\hline
3,5&\{0,1\}&\{0,2\}\\
1,7&\{0\}&\{0,1,2\}\\
3,7&\{0,1\}&\{0,1,2\}
\end{array}
$$
Indeed [Theorem 3.93w](../../exclusions/45-leaf-edge.md) excludes
masks $1,6$. Equal lists in a ten can be merged, giving nine
opposite ten, [impossible](../audit30/input/inputs.md).
Equal lists in the eleven are also impossible by merging and the
[30-event exclusion](../audit30/README.md).

## A nine and an eight

The same direction was [excluded already](MIXED_HIGH.md).
Let $x$ see nine in $B$ and only $q$ in $T$, where $q$ sees only
$b$ in $B$. Let $y$ see eight in $T$ and only $w$ in $B$, where
$w$ sees $c,d$ in $T$. If $w=b$ we can take $q=c$.
Test `98-overlap` gives $p_x+p_y<27/1000$.

Otherwise $q\notin\{c,d\}$. On the displayed columns $b,w$ and
$q,c,d$ both $x,y$ see exactly $w,q$. Of the other nine rows of
$A$ let $k$ see $b$. We have $1\le k\le9$ by positivity. The
complementary $9-k$ rows see $q$ by maximality. Group these
rows according to the two classes, using no further contacts.
The nine tests `98-k` give $p_x+p_y<27/1000$ except for $k=4$,
where they give $p_x+p_y<553/20000$. In this case isolate a row
of mass at most $9/100$ in each of the two possible classes. The
two `98-light` tests now give $p_x+p_y<27/1000$.

## A nine and two sevens

A seven with a singleton short list has mass below $191/5000$.
Such a seven is excluded since $1/120+191/5000+1/16<1/9$.

Choose a seven of masks $3,5$ if one occurs, orienting it
towards $B$. The nine must then be towards $T$, since a nine
towards $B$ would give a singleton in $T$ alongside two
doubletons, violating Theorem 3.93w. Its short-list member in
$B$ sees a single event of $T$, so cannot be column 0. If it is
column 1 or 2 these are equivalent. Otherwise label it column 3.
Tests `97-0-1` and `97-0-3` give a combined mass below $7/144$
for this seven and the nine. Adding the other seven gives a
contradiction since $7/144+1/16=1/9$.

Both remaining mask types have mass below $13/250$. For $3,7$
test `7-nested` strengthens this to $47/1000$, and
$1/120+47/1000+13/250<1/9$. Thus both sevens have type $1,7$.
Choose one oriented towards $B$. If the nine is towards $T$ the
same two positions as before suffice, since 0 belongs to both
lists. Tests `97-1-1` and `97-1-3` again give $7/144$.
If the nine is towards $B$ the two events share the sole singleton
towards $B$ in $T$ by Theorem 3.93w. Test `97-share` gives combined
mass below $59/1000$, and $59/1000+13/250<1/9$.

## Two eights and a seven

The seven must have masks $3,5$ since
$2\cdot59/2000+13/250<1/9$. Orient it towards $B$.
If both eights are also towards $B$, their single short-list
members in $T$ are distinct. If both are outside the seven's
short list, the three lists use four events of $T$ with total
mass at least $1/3$. The [two-step inequality](MIXED_HIGH.md)
summed over the three high events gives
$$
4\le18\cdot\tfrac19+6\cdot\tfrac13<1+1+2,
$$
a contradiction.

Thus some eight either shares a short-list member with the seven
or is towards $T$. Sharing gives one case by symmetry,
`87-share`. In the opposite direction the eight's single
short-list member in $B$ can be column 0, 1 or 3 up to symmetry.
Its complete two-element list in $T$ then contains both, one or
neither of the seven's short-list members. The other members may
be given fresh labels. These are tests `87-0`, `87-1`, `87-3`.
In all four tests mark the second eight with arbitrary contacts.
Imposing its mass at most $59/2000$ and total mass at least $1/9$
on the three gives contradictions.

## Certificate details

The [checker](mixed_high_budget.py) verifies the
[22 integer separators](mixed_high_budget.json.gz) as in
[the singleton test](MIXED_HIGH_LEAF.md). The Gram order is at most
34. Run **python3 -B -S mixed_high_budget.py**. Optional regeneration
uses **python3 -B mixed_high_budget.py --generate**.

Except for `7-nested`, which uses the individual test in
[the two-step note](MIXED_HIGH.md), take the Gram of the state
and all three context projections of every displayed event or
group sum, using real products after projection. The projection
and contact identities are as in
[the grouped Gram test](MIXED_HIGH_LEAF.md#the-local-gram-test).
Additionally use the following rules.

* The mass of a group of $n$ events is at most $n/9$. Each displayed
  member of a ten has mass at least $27/1000$ by the reflection bound.
* A list is closed if all its members are displayed. On every
  specified closed list into side $D$, the inner products of the
  starting vector with the listed members sum to its mass. Its
  projection into $D$ is orthogonal to that of any mark that
  misses the entire list. If all the members themselves have
  closed lists into side $E$, that projection is orthogonal to
  the undisplayed events of $E$. Hence its product with the sum
  of the displayed events of $E$ equals the starting mass.
* For a partially displayed side of size $s$ with $r$ marks of sum
  $F$ and mass $p$, the residual has mass $1-p\le(s-r)/9$.
  For opposite projections $P,Q$, applying the grouped Cauchy
  inequality to $\psi-F$ gives
  $(s-r-9)(1-p)+8p-8(PF,QF)\ge0$.
  When the entire eleven is grouped, its sum equals the state
  and the grouped Cauchy inequality applies to every union of
  whole groups.

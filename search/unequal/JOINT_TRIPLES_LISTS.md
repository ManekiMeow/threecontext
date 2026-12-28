# Three lists inside seven points

The [triple experiment](PLAN31.md#stopping-rule) led to a scalar condition
that requires no new variables. It applies to every degree-five direction
or combination in the plan. It uses triangle freedom and the probability
bound $p_i\le 1/9$. No dimension, field, uniformity, minimality or
maximality assumption is needed.

## Scoring two lists

Take physical order $(A,B,C)$ of sizes $(a,b,10)$. Write $S_y=N_C(y)$.
Choose **any** family $H\subseteq A$ with $|S_y|=4$ for each $y\in H$.
The implementation takes all such events, then just those also having
$d_B(y)=3$. For distinct $y,z\in A$ put $m=|S_y\cap S_z|$ and define
$w(y,z)$ by these rules.

* Both in $H$. Use $3m-5$ clipped to $[-2,4]$, giving the scores
  $-2,-2,1,4,4$ for $m=0,1,2,3,4$ respectively.
* Exactly one in $H$. Write $k$ for the list size of the other endpoint.
  Use $0,1,2$ according as $2m$ is less than, equal to or greater than $k$.
* Neither in $H$. Use zero.

**For any three events of $A$ whose lists lie in at most seven points,
their three pair scores sum to a nonnegative number.**

A negative pair $y,z$ must have both endpoints in $H$. Its lists
intersect in exactly one point, since they cannot be disjoint.
Their union has seven points and contains the third list $S_x$. Thus
$|S_x\cap S_y|+|S_x\cap S_z|\ge |S_x|$.
If $x\notin H$, its two scores therefore sum to at least two.
If $x\in H$, either both intersections have size at least two, or one
has size at least three. In the first case the two scores are each at
least one, in the second one is four and the other is at least minus two.
This pays for the negative pair in every case.

## Summing over common neighbors

Fix $i\in B$ and write $R=N_A(i)$, $d=|R|$. All $S_y$ for $y\in R$
lie in $C\setminus N_C(i)$ by triangle freedom. When $d\ge3$ and
$d_C(i)\ge3$, sum the preceding inequality over all triples in $R$.
Each pair occurs $d-2$ times. Thus the sum of pair scores in $R$ is
nonnegative.

To allow any degrees, also include a correction when $d=2$ or $d_C(i)<3$.
In these cases the sum of scores in $R$ is at least
$-2\binom{|R\cap H|}{2}\ge -(d-1)|R\cap H|$.
For $d<2$ both the sum and this correction vanish.

For $q_i=1$ and $q_i=10-90p_i$, multiply by $q_i\ge0$ and sum over $i$.
The resulting inequality is
$$
 \sum_{\{y,z\}\subset A} w(y,z)
    \sum_{i\in N_B(y)\cap N_B(z)} q_i
 + \sum_{\substack{y\in H,\ i\in N_B(y)\\
          d_A(i)=2\ \mathrm{or}\ d_C(i)<3}}
        (d_A(i)-1)q_i\ \ge\ 0.
$$
The correction is empty throughout the 3–5 degree regime.

In [joint_triples.py](joint_triples.py), for a same-context profile
of frequency $r$ with $n$ common neighbors in $B$, the inner sum
contributes $nr$ or $10nr-9G_{TT}$ to the pair average. Here $T$
is the common cell and its diagonal averages $10\sum_{i\in T}p_i$.
Multiply by $\binom a2$ since both endpoint orders have the same weight.
The correction uses the $A,B$ edge profiles, multiplied by $ab$, with
$q_i$ read at the second endpoint. These sums average over physical
orders with the stated sizes.

Call `joint_triples.apply(s)` after `unequal.build`.
Run `python3 -B -S control_triples.py` with assertions enabled.
The check tests the three-score inequality on all eight membership
counts totaling seven, including the cell outside all three lists,
for every allowed selection of endpoints. It also compares the rows to
integer sums for both H33 splits with a ten. H33 itself has no ten.

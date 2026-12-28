# Matching two lists against a third context

These are necessary conditions for a three-context GHZ realization over
either field, in any dimension. The [four-cycle test](joint_triples_cycles.py)
needs only triangle freedom and the probability bound $p_i\le 1/9$.
The graph can have extra edges of zero amplitude. The test allows arbitrary
context sizes and requires no new coordinates.

## A four-cycle and the events it misses

In physical order $(A,B,C)$ of sizes $(a,b,c)$ assign a weight
$D_k=10-90p_k\ge 0$ to each event in $C$. Write $D(S)=\sum_{k\in S}D_k$,
so $D(C)=10(c-9)$. For an unordered pair $y,z\in A$, let
$U(y,z)=N_C(y)\cup N_C(z)$ and $m_B(y,z)=|N_B(y)\cap N_B(z)|$.
Take two common $B$-neighbors $i,j$ of $y,z$. Every member of the
first pair is adjacent to both members of the second, so triangle freedom
makes $U(y,z)$ and $U(i,j)$ disjoint. Sum
$$
 D(C\setminus(U(y,z)\cup U(i,j)))\ge0
$$
over all such four-cycles. Grouping by the two pairs in turn gives
$$
 \sum_{\{y,z\}\subset A}\binom{m_B(y,z)}{2}D(U(y,z))
 \ \le\
 \sum_{\{i,j\}\subset B}\binom{m_A(i,j)}{2}\bigl[D(C)-D(U(i,j))\bigr].
$$

For a same-context profile with frequency $r$, the contribution of
$D(U(y,z))$ to its pair average is $10|U(y,z)|r-9\sum_T G_{TT}$,
summing the Gram diagonals for the nonempty marked cells in $C$.
The cell sums consist of orthogonal events, so each diagonal is the
profile average of $10\sum_{k\in T}p_k$. These expressions are symmetric
in $y,z$. Multiply by $\binom a2$ to recover the unordered first-side sum
from ordered samples. The second side uses $\binom b2$ and order $(B,A,C)$.
Exchanging the first two contexts pairs up the physical orders
bijectively, even for equal sizes.

Call `joint_triples_cycles.apply(s)` after `unequal.build`.
There are two inequalities for $(10,10,11)$. Run
`python3 -B -S control_triples_cycles.py` with assertions enabled to compare
both sides of the calculation to direct event-by-event integer sums.
H33 itself has no four-cycles. The asymmetric and all-unequal splits
contribute 34 and 173 cycles across the tested physical orders.

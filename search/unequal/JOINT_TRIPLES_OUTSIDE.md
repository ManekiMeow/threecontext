# A marked event outside two lists

Retain the notation, assumptions and integer scores
of [the three-list test](JOINT_TRIPLES_LISTS.md). The following variant
weights each pair $y,z\in A$ by the deficit *outside both lists*
$$
 D(C\setminus(S_y\cup S_z)),\qquad
 D(X)=\sum_{v\in X}(10-90p_v).
$$
Here $|C|=10$, so $D(C)=10$.

Fix $i\in B$ and $v\in C$. Write $R=N_A(i)$, $d=|R|$.
Sum the scores of unordered pairs in $R$ only when $v$ misses both
endpoints. For $d,d_C(i)\ge3$ this sum is nonnegative.
Indeed every list lies in $C\setminus N_C(i)$, which has size at most
seven. If a retained pair has negative score, its two lists together
use all seven available points. Hence $v$ misses **every** endpoint
in $R$. In this case the retained sum is the whole sum, nonnegative
by the three-list test. If no retained score is negative the result
is immediate.

As before, when $d=2$ or $d_C(i)<3$, add $(d-1)|R\cap H|$ to
the retained sum. This suffices even after omitting pairs, since every
negative pair lies in $R\cap H$ and has score at least minus two.
Multiply by $10-90p_v\ge0$ and sum over $i,v$. The result is
$$
 \sum_{\{y,z\}\subset A}
   w(y,z)\,|N_B(y)\cap N_B(z)|\,D(C\setminus(S_y\cup S_z))
 +10\sum_{\substack{y\in H,\ i\in N_B(y)\\
          d_A(i)=2\ \mathrm{or}\ d_C(i)<3}} (d_A(i)-1)\ge0.
$$
Only the first term occurs under degrees 3–5.

The [implementation](joint_triples_outside.py) uses the same sampling
multipliers as the unweighted three-list test. If $U=S_y\cup S_z$,
the outside deficit contributes $10(1-|U|)r+9\sum_T G_{TT}$ to a
same-context pair average of profile frequency $r$. The sum is over
the marked cells in $C$, as in [the four-cycle test](JOINT_TRIPLES.md).
Call `joint_triples_outside.apply(s)` after `unequal.build`.
Run `python3 -B -S control_triples_outside.py` to check integer scores
separately for every $i,v$ on both H33 splits with a ten and to compare
the weighted sums to each generated row.

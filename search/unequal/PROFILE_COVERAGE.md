# Why twelve ordered pair profiles were missing

[Check of Theorem 1.19](../check31/README.md) · [Uncovered profiles](../check31/programs/rows/missing_profiles.json) · [Checker](check_profile_coverage.py)

**Result.** None of the twelve ordered pair profiles absent from the
referee's test graphs can occur even on a maximal triangle-free graph
with distinct lists and directed degrees between three and five. The
remaining 2,408 profiles each have an explicit graph witness among
the [164 covering samples](../check31/programs/rows/base/cov.json).
This is coverage of local profiles by graphs.
It gives no positive semidefinite realization and does not check the
coefficient generator.

## A necessary inequality for a five

Use contexts $A,B,C$ of sizes $a,b,c$, each at least ten, with edges
between contexts only. Take a maximal triangle-free graph with all
directed degrees in $[3,5]$. Assume distinct lists in each direction,
meaning that two events of one context have different neighbor sets
in each other context. For a hypothetical positive $(10,10,11)$
realization the [merger argument](MODEL.md#coverage) gives this
property. No further quantum condition or expansion bound enters the
proof below.

Choose $x\in A$ with five neighbors in $B$ and **any** $y\in B$.
They may be adjacent. Write
$$
\begin{aligned}
 P&=N_C(x),& Q&=N_C(y),& R&=C\setminus(P\cup Q),& r&=|R|,\\
 U&=N_B(x)\setminus\{y\},& V&=N_A(y)\setminus\{x\},&
 D&=A\setminus V,& s&=|D|.
\end{aligned}
$$
Then
$$
\boxed{r\ge1,\qquad r+s\ge8.}
$$

To see this, put $J_w=N_C(w)\cap R$ for $w\in U\cup V$. Every
$v\in V$ has $J_v\ne\varnothing$. Otherwise $N_C(v)\subseteq P$
because it misses $Q$. Then $v$ sees all five neighbors of $x$ in
$B$ by maximality, and equality of their $B$-lists is forbidden.
This proves $r\ge1$ since $|V|\ge2$.

For $u\in U$ and $v\in V$, any common neighbor in $C$ lies in $R$,
since $u$ misses $P$ and $v$ misses $Q$. Thus
$$
v\in N_A(u)\quad\Longleftrightarrow\quad J_u\cap J_v=\varnothing
$$
by triangle freedom and maximality. In particular $J_u$ determines
the part of the $A$-list of $u$ in $V$.

Suppose $r+s\le7$. Since $s\ge5$, we have $r\le2$. Each $u\in U$
has at least $3-|J_u|$ neighbors in $Q\setminus P$. Their $A$-lists
avoid both $N_A(y)$ and $N_A(u)$ by triangle freedom, hence lie in
$D\setminus N_A(u)$. These lists have size at least three. When
there are at least two of them, they need at least four positions by
distinctness. Therefore
$$
|N_A(u)\cap D|\le s-3-\mathbf 1_{|J_u|\le1}.
$$
If $J_u=R$, then $u$ sees no member of $V$ and the displayed
bound is at most two, a contradiction.

* If $r=1$, all $J_u$ are empty. Every $u$ sees all of $V$ and also
  $x$. This fixes its entire $A$-list since $|V|=a-s\ge4$ and the
  maximum is five. Distinctness fails because $|U|\ge4$.
* If $r=2$, then $s=5$. The bound gives $N_A(u)\cap D=\{x\}$
  because every $J_u$ is proper. Thus $J_u$ determines the entire
  $A$-list. There are just three proper subsets of $R$ for at least
  four members of $U$, again impossible.

## Exact coverage check

Run these checks from this directory.

```sh
python3 -B -S check_high_profiles.py --upper 5
python3 -B -S check_profile_coverage.py
```

The first compares an independent reconstruction with the full
production domain. The second compares that reconstruction with the
referee's own catalogue, tests the inequality in both possible orders of the two marks, and
compares its rejected set with the referee's file. It also checks the
164 covering graphs and reads off every ordered profile on them.
The samples include 75 with all three five families present, 50 with
$YZ$, 21 with $XY$, 12 with $Y$, 5 with $Z$ and one without fives.
The profile catalogue allows all three families without requiring their
presence. The filter is a consequence of the graph assumptions and need not be
inserted into the original proof. In particular the archived
certificates still use the larger domain.

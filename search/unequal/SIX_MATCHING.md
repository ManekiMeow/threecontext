# A matching and the exact list at the common position

[Integer replay](six_matching.py) · [Certificates](six_matching.json.gz) · [Independent check](audit_matching.py)

Assume a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed
degrees at least three. As in [the coverage result](SIX_EMPTY.md),
suppose $x$ in the eleven $A$ sees six positions $W$ in a ten $B$.
It sees the triple $Y$ in the other ten $T$. Then

* There is a **perfect matching** between $E$ and $b_1,b_2,b_3$.
* The position $b_*$ sees **exactly one** event of $R=T\setminus Y$.
  Thus the other six members of $R$ see members of $E$ by maximality
  at their missing pairs with $b_*$.

Here $E$ consists of the three events of $A$ missing all of $Y$.
Write $J=N_T(b_*)\setminus Y$. By the [seven-event test](SEVEN_LABELS.md),
$|J|=0$ or $1$.

## Lists and contacts

Use the [companion partition](SIX_COMPANION.md). Write $c$ for the
second common neighbor of $Y$ in $A$. With $K=N_T(c)\setminus Y$,
$H=W\setminus N_B(c)$ and $(k,h)=(|K|,|H|)$, we have
$$
 K\cap J=\varnothing,\qquad (k,h)\in\{(1,2),(1,3),(2,3)\}.
$$
Use the original [contact table](SIX_RIM.md) with $E$ now separated
into $e_1,e_2,e_3$. Separate $K,J,R\setminus(K\cup J)$ and
$H,W\setminus H$, dropping empty groups. Prescribe both lists of
$x,c$, both lists of the three $y_i$, all contacts of each $D_i$
to $B\setminus W$, and both lists of $b_*$. The members of $J$
miss $E$ by triangle freedom. The members of $K$ miss $W\setminus H$
for the same reason. If $k=1$ all contacts from $K$ to $H$ are
required by maximality on the missing pairs between $c$ and $H$.

By the [Hall reduction](SIX_EMPTY.md#reduction-to-a-matching), if
a matching fails, the three lists in $E$ are, after relabeling,
$$
 \{e_1\},\quad\{e_1\},\quad\{e_2,e_3\}.
$$
Impose those exact lists. All six choices of $(k,h,|J|)$ give
integer contradictions. Next suppose $J$ is empty and use only
the contacts $b_i,e_i$ from a matching, leaving the other six
contacts free. All three choices of $(k,h)$ give contradictions.

## Checks

Use the [grouped projection inequalities](SEVEN_SHADOW.md#verification)
with coordinate bound ten. Average over simultaneous permutations
of $Y,D_i,b_i$ and permutations of $E$ preserving the marked entries.
This is a symmetry of the conditions only.

Run `python3 -B -S six_matching.py` and
`python3 -B -S audit_matching.py`. The latter checks all 138 labelled
triples of nonempty proper subsets of $E$ with union $E$. Exactly
nine fail to have a matching, all of the stated form. It reconstructs
the contacts on individual events and checks the resulting grouped
conditions on 227,118 ordered column pairs. Two integer expansions
agree. The largest of the nine upper bounds is $-638147618146144372$.

The optional numerical regeneration command is
`python3 -B six_matching.py --generate`. The matching case $(1,2,0)$
uses dense factorization for the proposal because the chordal proposal
lost positivity. The same integer checks apply in every case.

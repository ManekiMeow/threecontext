# The four positions missed by a six with three companions

[Integer checker](six_four_positions.py) · [Certificates](six_four_positions.json.gz) · [Independent check](audit_four_positions.py)

Consider a positive $(10,10,11)$ realization over either field in any
dimension. Take a maximal triangle-free extension with all directed
degrees at least three. In a ten $A$ let $z$ see six positions $Q$ in
the other ten $T$ and let $V=T\setminus Q$. Write $B$ for the eleven
and $Z=N_B(z)$. Suppose exactly four members of $A$ see all of $Z$.
They form the set $S$ of $z$ and its [three companions](SIX_BALANCED.md).

**Result.** Suppose one member of $Z$ sees all of $V$. Up to relabeling,
five possibilities for the four lists $N_A(v)$ with $v\in V$ suffice.
At least three of the four lists have size three and the fourth has
size three or four. These are necessary conditions only.

## Labels and forced contacts

The [six-between-tens result](SIX_ACROSS.md) gives $|Z|=3$. The
$T$-lists of members of $Z$ lie in $V$ and are distinct. Equal lists
would allow a merger in $B$, contrary to the
[thirty-event exclusion](../audit30/README.md). Thus $\ell=2$ or $3$
of them are triples
$$
 N_T(b_i)=V\setminus\{v_i\},\qquad 1\le i\le\ell,
$$
with different omitted positions $v_i$. Call the $v_i$ indexed positions
and the other $4-\ell$ positions unindexed. The stated result concerns
$\ell=2$, when the third member of $Z$ sees all of $V$.

For $a\in A$ put $P_a=N_T(a)\cap V$. By maximality, for each
$b\in Z$ we have $a\sim b$ exactly when $P_a\cap N_T(b)=\varnothing$. Thus
$P_a=\varnothing$ exactly on $S$. Outside $S$, the only way to see
any member of $Z$ is to have $P_a=\{v_i\}$, in which case $a$ sees
just $b_i$ within $Z$. There is at least one such $a$ for each $i$
because the missing contact $b_i,v_i$ needs a common neighbor.
There is at most one because $b_i$ sees all four members of $S$ and
[has at most five neighbors in $A$](SIX_ORIGIN.md).

Name this unique event $d_i$ and put
$E=A\setminus(S\cup\{d_1,\ldots,d_\ell\})$. We have
$$
 |E|=6-\ell,\qquad N_A(v_i)=\{d_i\}\cup L_i,\qquad
 L_i\subseteq E,\quad |L_i|\ge2.
$$
Each unindexed position sees only members of $E$. Use digits for
members of $E$, so `02` denotes the set $\{0,2\}$. The tables
record just the $L_i$, leaving the forced $d_i$ implicit.

## Two indexed positions

Here $E=\{0,1,2,3\}$. The two unindexed positions have distinct
$A$-lists by [invertibility](TT_SIGN_RANK.md), so their sizes are
$(3,3)$ or $(3,4)$. Use the [separate exclusion of the $(3,4)$
case](SIX_TWO_COMPANIONS.md#two-indexed-positions) here. Label the two triples `012` and `013`.
The two common members and the two remaining members can each be
interchanged independently, allowing an exchange of the unindexed
positions. The indexed positions can also be interchanged together
with their $b_i,d_i$ labels.

Neither $L_i$ contains both 0 and 1. Otherwise it is `01`, `012` or
`0123` up to exchange of 2 and 3. Mark the two unindexed positions
and this $v_i$. Tests `2-01`, `2-012` and `2-0123` exclude all three.

This leaves three forms for $L_i$. It can be a pair crossing from
$\{0,1\}$ to $\{2,3\}$, the pair `23`, or a triple containing `23`.
For two crossing pairs, each of their two entries may agree or differ.
For a crossing pair and a triple, or for two triples, only agreement
on the member of $\{0,1\}$ matters. When one list is `23`, the form
of the other determines the pattern up to relabeling.
This gives the following table.

| Forms of the lists | Excluded $L_1,L_2$ | Retained $L_1,L_2$ |
| --- | --- | --- |
| Two crossing pairs | `02,02`, `02,03`, `02,13` | `02,12` |
| Crossing pair and `23` | | `02,23` |
| Crossing pair and triple | `02,023` | `02,123` |
| Two copies of `23` | | `23,23` |
| `23` and triple | | `23,023` |
| Two triples | `023,023`, `023,123` | |

## Exact tests

In [the projected Gram argument](SIX_BALANCED.md#integer-tests)
interchange the two tens. Mark three or four members of $V$ in $T$,
listing the unindexed positions first. Partition $A$ by the exact
masks of neighbors among the marks, using the lowest bit for the
first mark. Include the group of mask zero. The entry for an indexed
position uses its whole list $\{d_i\}\cup L_i$.

For a group $G$ of $m$ events define its deficit
$D(G)=m-9p(G)$. These quantities are additive and nonnegative.
By [the companion mass bound](SIX_BALANCED.md), $p(S)<7/20$, so
$$
 D(S)>17/20,\qquad D(A\setminus S)<3/20.
$$
Every member of $S$ misses all the marks, even when only three
positions are marked. The zero-mask group contains $S$ and every
positive-mask group lies outside $S$. The only added inequalities
are therefore
$$
\begin{aligned}
 (20m-17)(\psi,\psi)-180(f_G,\psi)&\ge0 &&\text{for mask zero},\\
 180(f_G,\psi)-(20m-3)(\psi,\psi)&\ge0 &&\text{for positive masks},
\end{aligned}
$$
where $f_G$ sums the weighted event vectors and $\psi$ is the unit
state. No contact outside the marked lists has been specified in these
Gram tests.

The [checker](six_four_positions.py) verifies the three tests with
three marks and the six with four marks by integer positive definite
combinations. The [independent check](audit_four_positions.py)
reconstructs the masks from the $S,d_i,E$ partition, compares all
2,892 scalar conditions as unordered lists of quadratic forms and
verifies positive definiteness by rational $LDL^\top$ factorization.

It also checks the table by permuting the named events in $E$ and
the indexed positions. With the unindexed lists fixed, the $11^2$
ordered choices of $(L_1,L_2)$ divide into 72 excluded by a
three-position test, 24 by four-position tests and 25 covered by
the five retained representatives.

```sh
python3 -B -S six_four_positions.py
python3 -B -S audit_four_positions.py
```

## Optional cross-check for three indexed positions

This separate test concerns $\ell=3$. The unindexed position sees
all of $E=\{0,1,2\}$ by the minimum degree. An indexed position
might at first see all three as well, in addition to its $d_i$.

* Two indexed positions seeing all of $E$ are impossible. Together
  with the unindexed position, in that order, the column counts
  on $A$ by increasing binary mask would be `51100003`. Test
  `3-012-012` uses the unconditional [three-row certificate](THREE_BY_THREE.md)
  for this profile, with the unindexed position moved first.
* With exactly one full $L_i$, the other two lists are equal or
  different pairs. The last two exclusions in the table cover both.
* With no full list, the three pairs are all equal, exactly two
  are equal, or all are different. Permuting $E$ induces all
  permutations of its three pairs.

| $L_1,L_2,L_3$ after the first test | Four-position test |
| --- | --- |
| `01,01,01` | excluded |
| `01,01,02` | excluded |
| `01,02,12` | retained |
| `01,01,012` | excluded |
| `01,02,012` | excluded |

Thus **no indexed position sees all of $E$**. Relabel $E$ by the
omitted events to get $N_A(v_i)=\{d_i\}\cup(E\setminus\{e_i\})$
with distinct $e_i$. The optional check reconstructs 1,552 scalar
conditions. Among the $4^3$ ordered choices of $(L_1,L_2,L_3)$, the
three-position test removes 10 and the four-position tests remove 48.
The last six choices are all relabelings of the retained triple.

```sh
python3 -B -S six_four_positions.py --ell 3
python3 -B -S audit_four_positions.py --ell 3
```

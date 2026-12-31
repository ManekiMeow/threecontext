# A far pair must leave five events uncovered

[Checker](far_cover.py) · [Three integer certificates](far_cover.json.gz) · [Reconstruction](audit_far_cover.py)

Consider any positive three-context GHZ realization over either
field in any dimension. Use any triangle-free extension. A pair
$x,y$ in one context $A$ is **far** if it has no common neighbor
in either of the other contexts $B,C$. Let $u,v$ count the events
in $B,C$ respectively that see **neither** endpoint.

**Theorem.** If $p_x+p_y\ge1/9$ then $u+v\ge5$. If one of
$u,v$ is zero, the other is at least six. In fact if the pair
covers either context then $p_x+p_y\le1/9$.

In a ten the mass hypothesis is automatic. Each of the other
eight probabilities is at most $1/9$ by [Lemma 1.1](../../RESULTS.md).
If another context is a ten, the [eight-row theorem](EIGHT_ROW_STRICT.md)
gives $9(p_x+p_y)>1.080319$, so both $u$ and $v$ are positive.
In particular, at $(10,10,11)$, writing $d$ for total degree,

$$
 x,y\text{ far in a ten}\quad\Longrightarrow\quad d(x)+d(y)\le16.
$$

This holds even with degree-one or degree-two events and without
maximality. With minimum directed degree three, in a maximal
extension any event reaching six has [total degree nine](SIX_ROLES.md).
Every far partner of such an event has total degree at most seven.
In particular the events reaching six in any given ten have
pairwise intersecting lists on at least one side for each pair.

## A sum-of-squares bound if one side is covered

Write $B_x,B_y$ for the sums of state-weighted vectors on the two
disjoint lists in $B$, and likewise in $C$. Use real parts of
Hermitian products. Put
$$
 S=B_x-B_y,\qquad T=C_x-C_y,\qquad D=f_x-f_y,
 \qquad p=p_x+p_y.
$$
Since $f_x$ is orthogonal to the complement of its own list and
the two lists are disjoint, $(D,S)=(D,T)=p=\|D\|^2$. If $u=0$,
then $B_x+B_y=\psi$. Triangle freedom gives
$B_x\perp C_x$, $B_y\perp C_y$. Hence $(S,T)=-\|T\|^2$ and
$\|S+2T\|^2=1$. Thus
$$
 0\le \|S+2T-3D\|^2 = 1-9p.
$$
The other order is identical.

## Three small Gram tests for the counting bound

Suppose $p\ge1/9$. Up to exchanging the last two contexts it
suffices to exclude $(u,v)$ bounded componentwise by $(0,5)$,
$(1,3)$ or $(2,2)$. These cover every failure of the two counting
claims. Pad a shorter list of uncovered positions with zero
vectors and zero projections.

Use three groups $x,y,A\setminus\{x,y\}$ in $A$. In each partner
context take the two lists as groups of unrestricted size, then
each uncovered position as a singleton. The first list is completely
joined to $x$ and misses $y$, and conversely for the second. Both
endpoints miss every uncovered event. Corresponding lists in the two
partners have no contact by triangle freedom. Leave all other
cross-context entries unspecified.

For each group $i$ let $P_i$ sum the projections on its event lines,
and $F_i=P_i\psi$. Use the [grouped projection Gram](SEVEN_SHADOW.md#verification)
on columns $(i,h)=P_h F_i$, with $(i,i)=F_i$. Forbidden projections
vanish. The following are the only inputs.

* The state has norm one. The groups in each context are orthogonal
  and their masses sum to one. For each target $h$ the projections
  onto it of the sums in another context add to $F_h$. Pair each
  such identity with every column.
* All columns use the same Gram matrix. Products with a bare vector
  can be evaluated after projecting it onto the target. For a common
  target, two projections of completely joined groups are orthogonal
  by triangle freedom when neither source is the target. For distinct
  targets a product vanishes when the targets have no contact, or
  when a projected source is completely joined to the opposite target.
  Indeed any nonzero summand in the latter case would give a triangle.
  Two projections of the same singleton onto distinct targets are
  also orthogonal. These facts apply after taking complex projections.
* Keep a principal submatrix of the Gram. Its positivity requires
  no rank assumption. The sole scalar inequality is $9p-1\ge0$.

The implementation uses the flag 1 for a singleton and 2 for
every unrestricted group. It uses no numerical group sizes in
any constraint. There are no trace variables. All Gram entries
have modulus at most one by contraction.

| Upper bounds on $(u,v)$ | Gram order | Integer upper bound |
| --- | ---: | ---: |
| $(0,5)$ | 36 | $-4092531918279450426$ |
| $(1,3)$ | 37 | $-2587672356978696708$ |
| $(2,2)$ | 39 | $-315140770612882222$ |

Run `python3 -B -S far_cover.py` and `python3 -B -S audit_far_cover.py`.
The latter reconstructs the contacts, all projection equations,
the scalar inequality and the selected submatrix, checks 11,534
ordered column pairs, and compares two integer expansions. The
table includes the residual allowance using the conservative bound
ten. Optional numerical regeneration uses
`python3 -B far_cover.py --generate`.

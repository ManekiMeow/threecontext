# A far pair must leave five events uncovered

[Checker](far_cover.py) · [Three integer certificates](far_cover.json.gz) · [Reconstruction](audit_far_cover.py)

Consider any positive three-context GHZ realization over either
field in any dimension. Use any triangle-free extension. A pair
$x,y$ in one context $A$ is **far** if it has no common neighbor
in either of the other contexts $B,C$. Let $u,v$ count the events
in $B,C$ respectively that see **neither** endpoint.

**Theorem.** In all sizes,
$$
  36(p_x+p_y)<u+v.
$$
Thus if $p_x+p_y\ge1/9$ then $u+v\ge5$. Under this mass hypothesis,
if one of $u,v$ is zero, the other is [at least seven and at least
eight in a ten](FAR_SHARP.md).
In fact if the pair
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

Use any triangle-free extension containing all nonzero contacts. Use the actual
orthogonal projections in the original Hilbert space, and write $(a,b)$ for
the real part of its inner product. Write an event $z$ also for its
state-weighted vector, so $(z,\psi)=\|z\|^2=p_z$ and each context sums to
the unit vector $\psi$. Write $P_A,P_B,P_C$ for projections onto the full
context spans. In particular $P_A\psi=P_B\psi=P_C\psi=\psi$.

## A subset inequality

For any $u$ events in $B$ and $v$ events in $C$,
write $U,V$ for their vector sums, respectively. Then
$$
 \|U-V\|^2\le\sum_{z\text{ selected}}\frac{\sqrt{p_z}-p_z}{2}
 \le \frac{u+v}{9}.
$$
Equality with the rightmost bound forces all selected events to have mass
$1/9$ and every selected line in $B$ to be orthogonal to every selected
line in $C$.

Indeed, for $z$ in $B$ set $R_z=(2P_A+2P_C-I)z$. By triangle freedom
$P_Az\perp P_Cz$, hence $\|R_z\|^2=p_z$ and $(R_z,\psi)=3p_z$.
This gives $p_z\le 1/9$, with $R_z=\psi/3$ at equality.
If $c$ in $C$ has nonzero Hermitian inner product with $z$, then they
have no common neighbor in $A$, so $(P_Az,c)=0$ and $(R_z,c)=(z,c)$.
Consequently a capped $z$ has $(z,c)=p_c/3>0$ at every such contact.

Let $M_z$ be the sum of the selected $c$ with $(z,c)<0$. Then
$\|\psi-2M_z\|=1$ since $M_z$ is an orthogonal subsum. Thus
$$
 -(z,M_z)=\tfrac12\big[(R_z,\psi-2M_z)-3p_z\big]
 \le\tfrac12(\sqrt{p_z}-3p_z).
$$
Reverse the roles for selected events of $C$. Counting each negative
term twice and dropping positive terms in the cross product gives
$\|U-V\|^2\le\sum_z[p_z-(z,M_z)]$, proving the first inequality.
The function $(t-t^2)/2$ is strictly increasing on $[0,1/3]$, proving
the second. The contact identity at a capped event proves the equality
claim, including for complex rays.

## The strict bound

For far $x,y$ in $A$ put $F=x+y$, $D=x-y$,
$p=p_x+p_y$. Let $B_x,B_y$ be the sums on the two disjoint lists
in $B$, and likewise for $C$. Take $U,V$ to be the uncovered sums in
these two contexts. Write $S=B_x-B_y$ and $T=C_x-C_y$. Then
$(D,S)=(D,T)=\|D\|^2=p$. Corresponding lists in different partners are
orthogonal by triangle freedom, so $(S,T)=-(\psi-U,\psi-V)$ and
$\|S\|^2=\|\psi-U\|^2$, $\|T\|^2=\|\psi-V\|^2$. Therefore
$$
 0\le \|S+T-2D\|^2=\|U-V\|^2-4p
 \quad\Longrightarrow\quad 36p\le u+v.
$$

Suppose $36p=u+v$. Then $S+T=2D$, all uncovered events are capped,
and their two spans are mutually orthogonal. Taking the product with
$S-T$ gives $\|S\|^2=\|T\|^2$, hence $u=v=k>0$ and $p=k/18$.
Project $S+T=2D$ onto the span of the $x$-list in $B$ using $Q_x$.
Since $Q_xC_x=Q_xy=0$,
$$
 2Q_x x=B_x-Q_x C_y=Q_x V.
$$
Likewise $2Q_y y=Q_y V$. The uncovered $B$-span is orthogonal to
both $F$ and $V$, so $2P_B F=P_B V$.
Sum the capped identities $R_z=\psi/3$ over the $k$ events in $V$ to get
$$
 P_B V=\tfrac{k}{6}\psi+(I/2-P_A)V.
$$
Since $F$ lies in the span of $A$ and $F\perp V$, the preceding two equations
give $\|P_B V\|^2=2(F,P_B V)=kp/3=k^2/54$.
But $I/2-P_A$ is half a reflection and takes $\psi$ to $-\psi/2$, so directly
$$
 \|P_B V\|^2=\frac{k^2}{36}+\frac{\|V\|^2}{4}
      -\frac{k}{6}(\psi,V)=\frac{k^2+3k}{108}.
$$
It follows that $k=3$ and $p=1/6$. Now $\|P_B V\|^2=1/6$,
$(\psi-U,P_B V)=1/3$ and $\|\psi-U\|^2=2/3$. Thus equality
holds in Cauchy and $P_B V=(\psi-U)/2$. For any covered event
$b$ of $B$ this gives $(b,V)=p_b/2$. Yet every one of the three
capped events in $V$ contributes either zero or $p_b/3$ to that
product. This contradiction proves strictness.
In particular $p\ge 1/9$ implies $u+v\ge 5$.

## A covered side

If $u=0$ then $(S,T)=-\|T\|^2$, so
$0\le\|S+2T-3D\|^2=1-9p$. If $p\ge1/9$, equality gives
$S+2T=3D$. Pairing with $S$ gives $1-2\|T\|^2=3p=1/3$.
Thus $\|V\|^2=2/3$ and $v\ge6$ by the cap. The other order is identical.

## Three small Gram tests for the counting bound

The following independent verification of the integer counting claims
is optional. Suppose $p\ge1/9$. Up to exchanging the last two contexts it
suffices to exclude $(u,v)$ bounded componentwise by $(0,5)$,
$(1,3)$ or $(2,2)$. These cover failures of the five-miss bound and of the preliminary
six-miss bound with a covered side. Pad a shorter list of uncovered positions with zero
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

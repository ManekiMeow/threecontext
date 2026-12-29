# Incidence constraints for ordered context sizes

[joint_incidence.py](joint_incidence.py) transports the neighbourhood,
commutator, incidence and projected incidence families of the
[30-event proof](../audit30/high/proof.md). It retains each order of the
three sizes and several inequalities separately for each root degree.
These are necessary conditions for real or complex GHZ examples, with no
dimension assumption. They do not prove an exclusion by themselves.

## Normalization and hypotheses

Let $(A,B,C)$ denote both the contexts and the corresponding orthogonal
projections. Their sizes are $o=(a,b,c)$. For an event $i$ write
$f_i=\sqrt{p_i}g_i$ with $g_i$ unit and $g_i^*\psi=\sqrt{p_i}>0$.
In each context the $f_i$ are orthogonal with sum $\psi$. Fix a triangle-free
extension of the inter-context support. Each joined pair of neighbourhoods
of one vertex spans orthogonal spaces. Write $(x,y)=\operatorname{Re}(x^*y)$,
also for complex scalar columns.

Average over the physical orders having size tuple $o$ and over uniform
$i\in A$. Include the indicator of the ordered degree $d=(h,k)$ in
each rooted average. Partner averages additionally use a uniform partner
among the $a-1$ remaining events in $A$ or the $b$ events in $B$.
For rooted vector Grams the code uses 100 times the average, with any
sum over partners taken **before** averaging. A single edge-profile Gram
uses 100 times a pair average. All additional variables are unscaled
averages of entries of Grams of vectors of norm at most one, so they have
absolute value at most one.

Use the notation of the audit, with $p=p_i$, $g=g_i$, $J=\psi\psi^*$,
$S=2(A+B+C)-3I-3J$ and $H=S^2$. If $R_B,R_C$ project onto the two
neighbourhoods, put

$$
\begin{gathered}
u=Bg,\quad v=Cg,\quad z=Cu,\quad w=Bv,\quad U=(I-A)u,\quad V=(I-A)v,\\
n=R_B\psi,\quad m=R_C\psi,\quad t=10p,\quad M=10\|n\|^2,\quad M'=10\|m\|^2,
\quad q=\|u\|^2,\quad q'=\|v\|^2 .
\end{gathered}
$$

The prime means that $B,C$ and both degree entries have been exchanged.
The probability cap $t\le l_d/r_d$ is the one in
[joint_density.py](joint_density.py), using the sector bound, the
[degree-two bound](SIMPLEX.md) and the [degree-three bound](ROWCAPS.md).
In particular $1-9p\ge0$. Since $R_B R_C=0$, $R_Bu=u$ and $R_Cv=v$,
the vectors $u,v,g-u-v$ are orthogonal, with state coefficients
$\sqrt p,\sqrt p,-\sqrt p$. Also $R_B w=R_C z=0$. Expanding gives

$$
Sg=2u+2v-g-3\sqrt p\,\psi,\qquad
Hg=g-4(U+V)+4(z+w)-9\sqrt p\,\psi,\qquad
\|Sg\|^2=1-9p .
$$

## Neighbourhood moments

The six-column Gram uses the scalars $1,t,M,M',q,q'$ without a factor
of 100. Applying Cauchy to the three orthogonal vectors and
$n,m,\psi-n-m$ gives $Mq\ge t$, $M'q'\ge t$ and
$(10-M-M')(1-q-q')\ge t$. The correct interval is

$$
10\max(0,h+9-b)\le9M\le10h
$$

because the sum of defects $1-9p_j$ in $B$ is $b-9$ and each defect
is at most one. Multiply each of the two slacks by its opposite, by
$q,q',1-q-q'$ and by both slacks of the primed interval. The expansion
of $M^2,MM'$ uses the changes of root below.

## Commutators

For $j\in B$ write $x_j=g_j^* x$, $\rho_j=\sqrt{p_i p_j}$. On edges take
the columns $(g_j^*g,\rho_j,U_j,V_j,z_j)$. On nonedges take
$(w_j,\rho_j,U_j,V_j,z_j)$. Let $G,N$ be their respective Grams summed
over those partners at the rooted scale. Endpoint reversal followed by
conjugation preserves the first three columns and sends $(V_j,z_j)$ to
$(w_j-z_j,w_j-V_j)$. Indeed $V_j=w_j-g_j^*ACg$ and $z_j=g_j^*CBg$.
On edges $w_j=0$, so one can identify variables up to a sign. On
nonedges impose the entire reversal identity after summing over roots
and degrees. The quadratic forms with coefficients $(1,-9,-4,-4,4)$
and $(4,-9,-4,-4,4)$ sum $|g_j^*Hg|^2$ on the respective sets.
Cauchy gives the bound $(1-9p_i)(1-9p_j)$ per pair, with the nonedge
sum obtained by subtracting the edge bounds from $(1-9p_i)(b-9)$.

The remaining commutator blocks are Grams of the following projected
vectors, using the exact expansions in the audit.

| Projection | Vectors before projection |
| --- | --- |
| $I-R_B-R_C$ | $g-u-v,\sqrt p\,\psi,U,V,z,w$ |
| $B-R_B$ | $w,\sqrt p\,\psi,U,V,z$ |
| $I-B$ | $g,v,U,V,z$ |

For the first block subtract the $G$ entries at positions $(1,2,3,4)$
and the primed $G$ entries at $(1,3,2,5)$, numbering from zero.
For the third block the $U,V,z$ submatrix is reduced by the corresponding
part of $G+N$, the Gram after projecting to $B$. Equate this latter sum
with the word moments of $x^* B y$ on those three vectors. The first
row of $G$ uses $(u,U)=q-\|Au\|^2$, $(u,V)=-(Au,Av)$ and
$(u,z)=\|z\|^2$. The curvature identity uses
$(Hg,Au)-(1-9p)q=4(Au,z+w)-9p+9pq$ with words $BACB,BABC$.
The spectral family's cyclic trace identifications handle changes of
root in these word moments.

## Projected incidence

The nine columns are
$X=(f_i,n,m,Bf_i,Cf_i,Cn,Bm,CBf_i,BCf_i)$.
Write $\mathcal T,\mathcal A,\mathcal P$ for the rooted Grams of
$X,AX,JX$. The existing twice-projected Gram is multiplied by ten to
obtain $\mathcal T$. The state components times ten are the appropriate
$t,M,M'$, so $\mathcal P$ consists of their second moments. In particular
$G_{11}=\mathcal P_{01}$ and $G_{14}=\mathcal T_{17}$.
In $\mathcal A$ the first row agrees with $\mathcal T$. For the entries
of $n$ against $Bf_i,Cf_i$ subtract $G_{12},G_{13}$ from $\mathcal T$.
Use the primed order for $m$ and add variables for the remaining entries.
The projected Gram retains the extra groups of other events in $A$, which
are already in its range. Also impose the Grams $\mathcal A-\mathcal P$
and $\mathcal T-\mathcal A$.

For $1\le i,j\le4$ use $SX_i=2AX_i+2X_{i+4}-X_i-3JX_i$ to obtain
the rooted Gram $\mathcal R$ of $SX_i$ as

$$
\mathcal R_{ij}=\mathcal T_{ij}+4\mathcal T_{i+4,j+4}
-2\mathcal T_{i+4,j}-2\mathcal T_{i,j+4}
+4\mathcal A_{i+4,j}+4\mathcal A_{i,j+4}-9\mathcal P_{ij}.
$$

The compression of $H$ to $B$ has trace $b-9$ and kills $\psi$.
Its compression to $R_B$ has trace $\Delta=h-9\|n\|^2$. Both are
positive semidefinite and bounded by their trace times the corresponding
projection, with the state removed in the first case. Writing $Y=(n,Bf_i)$
and using ordinary unscaled Grams inside the average gives the three
tests

* $(b-9)\operatorname{Gram}((I-J)Y)-\operatorname{Gram}(SY)\succeq0$.
* $r_d(\Delta\operatorname{Gram}(Y)-\operatorname{Gram}(SY))\succeq0$,
  with the nonnegative term $(l_d-r_dt)\Delta q/10$ added to the second
  diagonal. The entries involving $n$ use $(n,Bf_i)=p$.
* $(b-9-\Delta)\|\psi-n\|^2-\|S(\psi-n)\|^2\ge0$, by compression to
  $B-R_B$.

The two remaining cap tests multiply the Gram of $Z=(g,u,v,z,w)$
after projecting to $A-J$ or $I-A$ by $10(l_d-r_dt)$. These require no
extra variables because $\sqrt p\,Z$ is a sublist of $X$. For each sign
$\sigma$ take the rooted Gram of $(I-A)(n+\sigma m)$ and
$3\sqrt p\,(U+\sigma V)$, adding $(1-9p)\|U+\sigma V\|^2$ to the last
diagonal inside the average. Finally take the rooted Gram of
$(I-A)n,(I-A)m,f_i-p\psi,Sf_i$ separately for each degree. For example
$(f_i-p\psi,Sf_i)=2p(q+q')-p-3p^2$.

## Changes of root

Here $\mathcal T,\mathcal A,\mathcal R$ sum over all roots and degrees,
retaining the factor 100 and averaging over physical orders of each
fixed size tuple. Thus the code multiplies each rooted average by $a$.
The two marked-edge identities are
$\mathcal A_{35}(A,B,C)=\mathcal A_{18}(B,A,C)$ and
$\mathcal A_{36}(A,B,C)=\mathcal T_{67}(C,B,A)$.
For the first expand $n$ and exchange $i$ with the marked neighbour in
$B$. For the second expand $m$ and exchange $i$ with the neighbour in $C$.

Expand pairs of terms in $n$ by marking two events $j,l\in B$ and
counting their common neighbours in $A$. On the diagonal this count is
$d_A(j)$. Off the diagonal use ordered distinct pairs in $B$, multiplying
their average by $b(b-1)$. The table gives the summands before multiplying
by the count, with $q_A(j)=\|Ag_j\|^2$ and $t_j=10p_j$.

| Sum | $j=l$ | $j\ne l$ |
| --- | --- | --- |
| $\sum_i M^2$ | $t_j^2$ | $t_jt_l$ |
| $\mathcal T_{11}$ | $10t_j$ | $0$ |
| $\mathcal A_{11}$ | $10t_jq_A(j)$ | $100(f_l,Af_j)$ |
| $\mathcal T_{15}$ | $10t_jq_C(j)$ | $100(f_l,Cf_j)$ |
| $\mathcal R_{11}$ | $10t_j-9t_j^2$ | $400((Af_j,Cf_l)+(Cf_j,Af_l))-9t_jt_l$ |

For $j\in B,l\in C$ let $h_{jl}$ count their common neighbours in $A$.
Nonzero counts imply a nonedge. Sum the following over all these pairs
using the factor $bc$ on pair averages.

$$
x=100\sum h_{jl}(f_l,Af_j)=\mathcal A_{12},\quad
y=\sum h_{jl}t_jt_l=\sum_i MM',\quad
z_0=\sum h_{jl}^2t_jt_l.
$$

Put $e=\mathcal T_{56}$, $\alpha=\mathcal A_{16}$,
$\beta=\mathcal A_{25}$. Expansion gives
$\mathcal R_{12}=4(e+\alpha+\beta)-9y$ since $n\perp m$.
Append to the nonedge columns in the order $(B,C,A)$ the scalar
$h_{jl}\sqrt{p_jp_l}$. Its squared norm at this scale is $z_0$ and its
inner products are

$$
(x,\ y,\ -e,\ x-\alpha,\ \beta).
$$

Indeed the $U,V,z$ entries before multiplication by $100 h_{jl}$
are $-(Bf_l,Cf_j)$, $(f_l,Af_j)-(Bf_l,Af_j)$ and $(Af_l,Cf_j)$.
Keeping the two orientations distinct is essential.

## Exact controls

Run `python -B -S control_incidence.py` with assertions enabled.
[The control](control_incidence.py) reconstructs the columns from the
labelled state-weighted vectors. It checks every entry in every new
Gram, then verifies all equations, inequalities and PSD blocks including
the density, spectral and pair charge families by exact arithmetic.
The examples use observed profiles in place of minimality filters.

| Sizes | Incidence entries checked |
| --- | ---: |
| $(9,12,12)$ | 1,117 |
| $(10,13,13)$, asymmetric split | 3,687 |
| $(10,20,21)$ | 8,474 |

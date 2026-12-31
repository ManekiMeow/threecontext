# The common position has at most one extra neighbor

[Checker](seven_labels.py) · [Certificates](seven_labels.json.gz) · [Reconstruction](audit_seven_labels.py) · [Positive controls](control_seven_labels.py)

Use the [companion pattern](SIX_RIM.md) in a positive $(10,10,11)$
realization in any dimension, over either field. Assume a maximal
triangle-free extension with all directed degrees at least three
and an event $x$ of the eleven $A$ seeing six in a ten $B$.

**Result.** The position $b_*\in B$ seen by all three members of
$Y=N_T(x)$ has $d_T(b_*)\le4$. Equivalently $|J|\le1$.
Consequently at least six of the seven positions of $R=T\setminus Y$
see a member of $E$. In fact $N_T(E)=R\setminus J$ by maximality
at each missing pair with $b_*$, since $N_A(b_*)=E$.

## Inputs

Assume $|J|=2$. Use the three possibilities
$(|K|,|H|)=(1,2),(1,3),(2,3)$. Use the
[same groups and contacts](six_companion_star.py) as in the
[companion proof](SIX_COMPANION.md#separating-the-common-position-when-all-three-differences-have-size-two),
with $J\cap K=\varnothing$. Keep the base
[grouped test](SEVEN_SHADOW.md#verification), with the choice of
energy coordinates explained below.

For $v$ in a group $h$ outside $T$, put $M_v=N_T(v)\cap R$ and
$s_v=|M_v|$. The following lower and upper bounds are per event.

| Group $h$ | $\ell_h$ | $u_h$ | Reason |
| --- | ---: | ---: | --- |
| $x'$ | $|K|$ | $|K|$ | Definition |
| $D_i$ | 2 | 3 | [Two-ten list bound](SIX_RIM.md#a-bound-for-each-of-the-other-nine-rows-of-the-eleven) |
| $E$ | 3 | 4 | Same bound, including $t\le6-|J|$ |
| $b_i$ | 1 | 3 | Exactly two neighbors in $Y$, total three to five |
| $b_*$ | 2 | 2 | Assumption |
| $H,W\setminus H$ | 3 | 5 | No neighbors in $Y$, total three to five |

The omitted $x$ has $s_x=0$ and all seven event lines are orthogonal
to it. All these counts allow extension edges with zero amplitude.

## Weighted energies

Let $f_r$ be the individual state-weighted vectors, $P_v$ the
orthogonal projection onto the line at $v$ and $P_h$ the sum of those
projections in a group $h$. For a group $i$ let
$F_i=\sum_{r\in i} f_r$, $n_i=|i|$, $p_i=\|F_i\|^2$. Use real parts
of Hermitian products after applying complex projections. Write
$$
 e_{ih}=\sum_{r\in i}\|P_h f_r\|^2,\qquad
 G_h(i,j)=(P_h F_i,P_h F_j).
$$

For this test assign the base variable `tr(i,h)` the value
$n_i e_{ih}$. This differs in general from the group mass times
the trace of a product of projections. Here is why the base
inequalities hold with the new assignment. For $r\in i$ take the
columns $V_r=(f_r,(P_h f_r)_h)$ over the possible neighbor groups.
For a fixed $r$ the different projections are mutually orthogonal,
including across the opposite contexts by triangle freedom. Thus
$$
 n_i\sum_{r\in i}\operatorname{Gram}(V_r)
 -\operatorname{Gram}\left(\sum_{r\in i} V_r\right)\succeq0
$$
by Cauchy. The first term has top entry $n_ip_i$ and entries
$n_i e_{ih}$ in the first row and on the corresponding diagonal.
This gives exactly the base block. No other base test uses the
trace variable. For a singleton use $e_{ih}=G_h(i,i)$ directly.

## A projected simplex on the seven positions

Split $R$ into the groups $K,J,R\setminus(K\cup J)$. Below the
indices $i,j$ range over these groups and $h$ ranges over the
opposite groups of the table. Take vectors $w_r$ with
$(w_r,w_s)=7[r=s]-1$, for example $\sqrt 7$ times the centered
coordinate vectors. Put $\mu_v=\sum_{r\in M_v}w_r/s_v$.
Use the columns
$$
 L=\sum_{r\in R}f_r\otimes w_r,\qquad
 C_{hi}=\sum_{v\in h}P_v F_i\otimes\mu_v .
$$
Omit $C_{hi}$ if contact is forbidden. The new coordinates are
$$
 D_h(i,j)=(C_{hi},C_{hj})
 =\sum_{v\in h}(7/s_v-1)(P_v F_i,P_v F_j).
$$
Hence
$$
 (7-u_h)G_h\preceq u_h D_h,\qquad
 \ell_h D_h\preceq (7-\ell_h)G_h.
$$
Use equality when the bounds coincide. For $h\ne t$ the entry
$(C_{hi},C_{tj})$ equals $-(P_h F_i,P_t F_j)$. Indeed two event
lines with nonzero product have disjoint masks by triangle freedom,
so their mean labels have product $-1$. Also
$(L,C_{hj})=\sum_i D_h(i,j)$ since every contributing $r$ belongs
to $M_v$ and $(w_r,\mu_v)=7/s_v-1$ there.

## Subtracting the centered part

For fixed $h$ use the columns
$$
 Z_{hi}=\sum_{v\in h}\sum_{r\in i\cap M_v}
 P_v f_r\otimes(w_r-\mu_v).
$$
For each $v$, the centered labels are orthogonal to $\mu_v$.
They are also orthogonal to every label from a disjoint mask.
Thus these columns are orthogonal to every $C_{tj}$, and the
families $Z_h,Z_t$ are orthogonal when $h\ne t$. For $r,s\in M_v$
the centered product is $7[r=s]-7/s_v$. It follows that
$$
 B_h(i,j)=(Z_{hi},Z_{hj})=7[i=j]e_{ih}-G_h(i,j)-D_h(i,j).
$$
Require $B_h\succeq0$. The same product results if only the second
label is centered, so $(L,Z_{hj})=\sum_i B_h(i,j)$. Replace $L$
by $L-\sum_{h,i}Z_{hi}$. Its products with the other columns are
unchanged and its diagonal becomes
$$
 6\sum_i p_i-\sum_{h,i,j} B_h(i,j).
$$
This is where individual event energies enter the tensor test.

## Verification

Average over the six simultaneous relabelings of the three indices
in $Y,D_i,b_i$. Keep the Gram on sums over each column orbit and
the Gram on differences under a transposition. These are explicit
congruences. No automorphism of the original graph is required.
Multiply the residual and tensor blocks by the least common multiple
of the three root group sizes. Each new coordinate has absolute value
at most six since $0\preceq D_h\preceq6G_h$ and $G_h(i,i)\le1$.
The weighted trace coordinate is at most $n_i p_i\le n_i$.
The base coordinate bound ten therefore still suffices.

```sh
python3 -B -S seven_labels.py
python3 -B -S audit_seven_labels.py
python3 -B -S control_seven_labels.py
```

All three integer upper bounds are strictly negative. The largest
is $-251221215563166414$. The reconstruction checks 62,208 base
column pairs, all 1,197 added matrix entries, the scalar equations
and both integer expansions. The control builds the individual
tensor vectors on H33 and two refinements with unequal probabilities.
It tests 38 added blocks and compares 291 tensor entries exactly.
The controls use seven selected events and the degrees observed in
those examples. They test the identities independently of the
hypothetical companion pattern. Optional numerical regeneration uses
`python3 -B seven_labels.py --generate`.

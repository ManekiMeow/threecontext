# Fourth moments, squared defects and projection words for unequal sizes

[The generator](joint_spectral.py) extends the [coupled construction](../audit30/base/README.md#coupled)
and [higher moments](../audit30/high/proof.md) to three named sizes. These
are necessary conditions for real or complex positive events in any
dimension. No claim of infeasibility follows from adding the rows alone.

Build an `unequal.Bank` with `twice=True`, then call `joint_density.apply(s)`
and `joint_spectral.apply(s)`. The projection words use the variable
$[qM]_d$ shared with `joint_incidence.apply(s)`. After adding incidence
call `joint_spectral.pair_charge(s)` to include the last family. Omitting
incidence leaves some moments less constrained.

## Sampling and scales

Write $A,B,C$ for the projections in the physical order being sampled,
$o=(a,b,c)$ for their sizes and $g=g_i$ for a uniform unit event in $A$.
The phase is chosen so that $\langle g,\psi\rangle=\sqrt{p_i}$.
Put $t=10p_i$, $f_i=\sqrt{p_i}g_i$. For each $o$ average uniformly over
the physical orders with those sizes. Include the indicator for the
ordered root degree $d=(d_B,d_C)$ **inside** this average $[\cdot]_d$.
A prime exchanges $B,C$, the last two sizes and both degree coordinates.
A profile average instead includes the indicator for the entire profile
and a uniform partner $j$ in $A\setminus\{i\}$ or $B$. The partner counts
are $a-1$ and $b$. Only those factors change, since the base Gram uses
$10\operatorname{Re}\langle f_i,f_j\rangle$ for every size.

Let $(x,y)=\operatorname{Re}\langle x,y\rangle$, including for complex scalar
columns. Write $J=\psi\psi^*$, $F=A+B+C$ and
$$
S=2F-3I-3J,\qquad T=S^2,\qquad T_0=T+9J=(2F-3I)^2 .
$$
For each event the diagonal of $T_0$ equals one by triangle freedom, hence
$\delta_i=\|Sg_i\|^2=1-9p_i$. Set
$u=Bg,\ v=Cg,\ z=Cu,\ w=Bv,\ h=g-u-v$.
For the neighbor projector $R_B$ put $M=10\|R_B\psi\|^2$.
The summands in `root` are as follows.

| Names | Values before averaging |
|---|---|
| `r,t,second,q,w` | $1,t,t^2,q=\|u\|^2,tq$ |
| `m,y,qm,qm_other,mass2,mass_mix` | $M,tM,qM,qM',M^2,MM'$ |
| `K,U,C,X` | $\|Au\|^2,(Au,Av),\eta=\|z\|^2,\xi=(z,w)$ |
| `diag,diag_mix` | $q^2,qq'$ |
| `k,B` | $(Tg,Au)-\delta_iq,\ \|ATg\|^2-\delta_i^2$ |

$u,v,h$ are pairwise orthogonal with state components
$\sqrt{p_i}(1,1,-1)$. Root Gram tests use the scalar list $(1,t,q,q')$,
the vectors $(I-A)u,(I-A)v$, and the list $g,u,v$ under the same positive
operator used below for the frame. The three scalar slacks are the pairwise
products of $q,q',1-q-q'$.

The API returns full moments. Internally `SCALE` divides each new
root coordinate to keep it at most one in modulus. Use $0\le M\le10$,
$t\le10/9$, $\|Tg\|\le3\|Sg\|\le3$ and Cauchy. The two off-diagonal root
sums therefore have absolute values at most three and nine. Projection
words have modulus at most one. Nonedge products are divided by two,
and all other new pair coordinates have modulus at most one.

## Pair sums and local pencils

On a nonedge write $r_j=\sqrt{p_i p_j}$, $H_X=\langle g_j,Xg_i\rangle$
for a context $X$ containing neither root, and $s_{ji}=\langle g_j,Tg_i\rangle$.
Use the real Gram of the scalar columns $10r_j,H_X$, adding $s_{ji}$ on
same-context pairs. Missing common neighbors make the corresponding
$H_X$ zero. The squared norms of $H_X$ are at most $1/4$ by applying the
unitary $2X-I$ between orthogonal events. The probability slacks are the
products of two cap shortfalls and either shortfall times the other
endpoint probability, with integer denominators cleared. Summing
$t t_j$ over every partner in a context gives $10t$ including the root
if present. The same-context off-diagonal entries and the diagonal give
$K,U$ by expansion in the $A$ basis. On cross pairs, expansion in $B$
gives $\eta'$ since $Bv$ vanishes on the neighbors of $i$.

On $A$,
$$
ATA=A-9J+4A(BC+CB)A .
$$
Thus the code's cross term $40(x+y)-9tt_j$ equals
$100r_j\operatorname{Re}s_{ji}$ when $x=10(Bf_i,Cf_j)$ and
$y=10(Cf_i,Bf_j)$. Use $100(\delta_i\delta_j-|s_{ji}|^2)$
and the Gram of $10\sqrt{p_i}Sg_j,10\sqrt{p_j}Sg_i$. The two ordered
slacks are $90(8/45-p_i-p_j+6(Bf_i,Cf_j))$ and its exchange, by
[the ordered-path sum of squares](../audit30/high/proof.md#same-context-curvature-and-the-ordered-path).
All pair coordinates are invariant under endpoint reversal, which
conjugates the scalars. Exchanging the unused contexts on a same-context
pair also exchanges their distinguished projection labels.

For the degree cap $\alpha/\beta$ on $t$, weight the Gram of
$u,v,h,z,w,\sqrt{10t}\psi$ by $t$ and $\alpha-\beta t$.
The weighted entries $t\eta,t\eta',t\xi$ come from the second projections
in the current oriented view, including when $b=c$. Additionally use
$\beta$ times the Gram of $z,tz,\sqrt{10t}(I-R_C)\psi$ with the
nonnegative addition $(\alpha-\beta t)t\eta$ on the middle diagonal.
Here $R_Cz=0$, so the last diagonal before scaling is $10t-tM'$.
Include its exchanged version.

## Global sums and frame bounds

Use $\Sigma f$ to denote $\sum_o |\operatorname{Aut}|\,a\sum_d[f]_d$,
where $|\operatorname{Aut}|$ is the number of physical orders per size
order. This sums over all six orders and all root events. The four
forms in `s.spectral_traces` are
$$
Q=\Sigma q,\qquad D_*=\Sigma\|Au\|^2,\qquad
C_*=\Sigma(Au,Av)=\Sigma\eta,\qquad 2X_5=\Sigma\xi .
$$
Here $C_*$ is the **ordered** sum, twice the unordered convention in the
audit. There is no global cutoff on $D_*$. The upper limits on $20F$
off the state and on $4Q$ are respectively $(41,81)$ for three tens,
$(41,88)$ for two tens and an eleven or twelve, and $(45,89)$ for one ten
and two elevens. See [the unequal spectral proof](SPECTRUM.md) and
[the ten-event inputs](../audit30/input/inputs.md). Other shapes use
$F\le3I$ and $Q\le2N$ for $N=a+b+c$.

Taking the trace of $ATA B$ and summing over orders gives
$Q-54+16X_5$. Its diagonal contribution is $Q-9\Sigma(tq)/10$, giving
the equation on `k`. By the [power expansion](../audit30/high/proof.md#traces-and-the-local-pencil),
$$
\operatorname{tr}(FT^2)=N-243+16Q-16D_*-32C_*+160X_5 .
$$
Only the linear term in that expansion depends explicitly on $N$.
The last global slack is
$200\operatorname{tr}(FT^2)-100\Sigma\|ATg\|^2$, which equals
$200\sum_{A}\|(I-A)TA\|_{\rm HS}^2$ since each root context occurs twice.

## Root words and pair charges

`word` records $[(g,Wg)]_d$. Collapse repeated adjacent projections,
remove outer $A$'s, and identify reversal and the simultaneous exchange
of $B,C$, sizes and degrees. The weighted sum $a\sum_d[(g,Wg)]_d$ is
the real trace of $AW$ averaged over physical orders of those sizes.
Trace matching uses cyclic shifts, reversal, and a relabeling preserving
the size of **each distinct letter**. Distinct equal-sized contexts
remain distinct letters.

Use the words of length through three under $10(I-J)$ and through two
under $10(HI-20F+(60-H)J)$, with $H$ the stated bound on $20F$.
For the words starting in $X$ on the lists $(g,Au,Av)$, $(u,w)$,
$(v,z)$, use
$$
10\big((|X|-9)(X-J)-XTX\big).
$$
Indeed $XTX$ kills $\psi$, is positive and has trace $|X|-9$.
On a subset of $l$ mutually orthogonal events, the corresponding
compressions of $T_0,T$ are bounded by $l,\sum_j\delta_j$.
Apply the first bound to $u$ on $R_B$, $w$ on $B-R_B$ and the pair
$u,v$ on $R_B+R_C$. A singleton gives equality on $u$. Applying
the second bound to $u$ gives
$(d_B-9M/10)q-(u,Tu)\ge0$. Use also the exchanged statements.
The two remaining identities use
$(g,T_0Au)=(g,TAu)+9p_i$ and
$AT_0g=g+4ABCg+4ACBg$, with
$\|AT_0g\|^2=\|ATg\|^2+81p_i$.

For the grouped block project $u,v,z,w$ onto $A-g_i g_i^*$.
Append the disjoint partner sums $\sum_{j\in H}10r_jg_j$
grouped by the two common counts truncated at two and absence of either
first-root-only neighbor set. Their diagonal sums use $a-1$ partners.

[Pair charges](../audit30/high/proof.md#pair-charges) use the same
two-event Gram on each cross edge, with the Cauchy slack supplied by
incidence. Let $L=(h,u,v)$. For the neighbors and non-neighbors
$D\subset B$ separately take the averaged sum
$$
100\left[\sum_{j\in D}
\left(\delta_j G((I-J)L)
-G\big(\langle Sg_j,L_k\rangle:k=1,2,3\big)\right)\right]_d .
$$
Each summand is positive by Cauchy. The incidence tables already have
scale $100$ times the root average summed over partners. The two
defect sums are $d_B-9M/10$ and **$b-9-(d_B-9M/10)$**.

## Exact checks

Run `python3 -B -S control_spectral.py` with assertions enabled.
[The control](control_spectral.py) computes every new coordinate from
labelled physical events, including direct application of $S$ to the
weighted event vectors. It checks every equality and inequality and
tests the matrices by integer symmetric elimination. The three inputs
are H33 of sizes $(9,12,12)$, its asymmetric split $(10,13,13)$ and
its fully unequal split $(10,20,21)$. Only observed profiles enter
these controls. `python3 -B -S control_incidence.py` checks the
integration including pair charges. The controls exercise unequal
sampling and normalization. Their larger shapes use the generic frame
bounds and do not test the sharp spectral inputs for the target shapes.

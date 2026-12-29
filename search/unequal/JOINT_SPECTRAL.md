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

## A sharp seventh-degree trace inequality for two tens

For sizes $(10,10,10+r)$ with $r=1,2$ restrict to the state complement
and set $s=2F-3I$ there. Then
$$
\boxed{\quad\operatorname{tr}_{\psi^\perp} F\,P(s)\le191-27r,\quad
P(z)=53z-170z^3-43z^4+151z^5+50z^6.\quad}
$$
This strengthens the shape inputs to the relaxation. It is not an
exclusion. The projection examples at the end of [SPECTRUM.md](SPECTRUM.md)
for these ranks attain equality. Their only nonzero contributions are two
lines with $F=2$, and $r-1$ lines with $F=1$. Here $P(1)=41$ and
$P(-1)=-27$.

**Proof.** Pad the reduced space by zero projections to dimension $27+r$.
The sum of the reduced ranks bounds the dimension of their span.
Use $d=18+r$ and the eigenvalue order, notation and comparisons in
[the two-tens spectral argument](SPECTRUM.md#two-ten-event-contexts).
Thus the eigenvalues of $s$ comprise

* eighteen entries in $[-2,11/10]$,
* the entry $-x$ with $1\le x\le3$, and also $-y$ with $1\le y<2$ when $r=2$,
* nine discarded entries in $[-3,-x]$.

Write $e=\sum_{\rm discarded}(3+s)$ and let $v_1,v_2$ be the two
largest positive parts among the first eighteen. The comparison we need
is $v_1+v_2\ge x-1-e$. We also have
$\operatorname{tr}F=27+r$ and $\operatorname{tr}Fs^2=3+r$ on the complement.

Put $L(z)=(3+z)(122+57z^2-P(z))$ and
$H(z)=(3+z)(159+1500z^2-P(z))$. The following polynomial bounds have a
[short exact verification](check_frame_cut.py).

| Interval | Lower bounds |
|---|---|
| $[-2,11/10]$ | $L\ge364,\ H\ge477,\ H-11914\max(z,0)\ge-5442$ |
| $[-27/10,-1]$ | $L\ge412$ |
| $[-3,-1]$ | $L\ge-1/5$ |
| $[-2,-1]$ | $H\ge3372$ |
| $[-3,-27/10]$ | $H\ge11914(3+z)$ |

On any interval $[l,h]$ the check for $p\ge0$ verifies nonnegative
coefficients of $(1+t)^n p((l+ht)/(1+t))$ for $n=\deg p$, bisecting
first where needed. This covers $t\ge0$ and the endpoint by continuity.

For $x\le27/10$, sum the first three bounds on $L$ to obtain
$$
\operatorname{tr}L(s)\ge18\cdot364+r\cdot412-9/5 .
$$
Subtraction from $2(122(27+r)+57(3+r))$ gives an upper bound strictly
below $2(191-27r)$ on twice the desired trace.

For $x\ge27/10$, apply the positive-part bound on $H$ to the two
selected entries and the constant bound to the other sixteen.
Apply the last bound to $-x$ and all nine discarded entries. Thus
$$
\begin{aligned}
\operatorname{tr}H(s)
&\ge16\cdot477-2\cdot5442+3372(r-1)+11914(v_1+v_2+3-x+e)\\
&\ge16\cdot477-2\cdot5442+3372(r-1)+2\cdot11914 .
\end{aligned}
$$
Subtract this from $2(159(27+r)+1500(3+r))$ to get the claimed bound.

`frame_cut(s)` uses the projection words already present after
`joint_spectral.apply(s)`. The form `frame_trace` sums the word expansion
of $P(2F-3I)$ over roots, so it computes **twice** the full trace with
a leading $F$, and then subtracts the state contribution $6P(3)$.
`python3 -B -S check_frame_cut.py` verifies the scalar proof and the
word expansion. The H33 controls also check the trace expression directly
from the powers of a matrix similar to the normalized event Gram.

## A rank bound on the squared defect

Let $m=\min(b,c)$ and suppose $a>m$. Then
$$
\operatorname{tr}((ATA)^2)\ge (a-m)+\frac{(m-9)^2}{m-1}.
$$
For $a=11,m=10$ this gives $10/9$. To see this, on the state complement
let $D=B+C$. Each of $B,C$ acts injectively on the spectral subspace of
$D$ for $(0,1)$. Indeed $Bu=0$ would imply
$(u,D^2u)=\|Cu\|^2=(u,Du)$, impossible there for a nonzero $u$.
Hence $(2D-I)^2$ has at most $m-1$ eigenvalues below one. Its compression
to $\operatorname{ran}(A)\cap\psi^\perp$ agrees with that of $T$, since
$Su=(2D-I)u$ on this subspace. By min-max at least $a-m$ eigenvalues of
the compression are at least one. Their total with the remaining $m-1$
eigenvalues is $a-9$. The sum of squares is minimized by taking the
first $a-m$ at one and the others equal, as $(m-9)/(m-1)<1$.
`rank_cut(s)` implements this with the existing `B` root sums.

## Projecting entire degree classes

The [population moments](JOINT.md#counts-and-conditional-second-moments)
provide the Gram of $W_U=10\sum_{i\in U}(f_i-p_i\psi)$ for classes $U$
specified by a physical context and both ordered degrees. Each $W_U$
lies in its own context and is orthogonal to the state. The sum over
all classes of one context vanishes, so we may drop the last class of
each. Use all ordered degrees in `full` mode or clip both to $[2,4]$ in
`side` mode.

The same pair data determine
$$
G_X(U,V)=(W_U,XW_V),\qquad H_X(U,V)=(YW_U,ZW_V)
$$
where $H_X$ uses classes of $X$ and the other two physical projections
$Y,Z$ in increasing label order. Each pair contributes $100$ times
its uncentered product minus $t_i t_j$. Thus $G_X$ uses
$100(f_i,X f_j)-t_i t_j$. If either event belongs to $X$, this is
the original centered Gram contribution. Otherwise the projection
product is present in the two-root data. On the diagonal use
$10t_i\|Xg_i\|^2-t_i^2$.
For $H_X$ the contribution is $100(Yf_i,Zf_j)-t_i t_j$, whose first
term vanishes on the diagonal by triangle freedom. Multiply off-diagonal
profile averages by $a(a-1)$ or $ab$ and root averages by $a$.

`population_projections(s, mode)` first uses the Grams of $XW_U$ and
$(I-X)W_U$, omitting the identically zero columns of the latter.
Then take all $W_U$ and append $YW_U,ZW_U$ for the classes of $X$.
Every entry of the resulting Gram $M$ is an original product, an entry
of $G$ or an entry of $H$. Assign each column to its own context or
the projection that produced it. Let $D$ keep entries of $M$ between
columns assigned to the same context and set the others to zero.
Use both
$$
M\succeq 0,\qquad H_{\rm cap}D-20 M\succeq 0,
$$
where $H_{\rm cap}$ bounds $20F$ off the state. Indeed the restriction
of the addition map from the direct sum of the three reduced contexts
has squared norm $\|F|_{\psi^\perp}\|$. The bound applies even though
the columns in each context need not be orthogonal.

One representative $X$ of each size suffices to add necessary
conditions. No new variables are needed. The direct calculation in
`control_spectral.py` compares each matrix entry for both groupings
with products of explicit projected vectors in all physical orders.

## A second sharp trace bound using the largest positive eigenvalue

For the same sizes $(10,10,10+r)$, $r=1,2$, one also has
$$
\operatorname{tr}_{\psi^\perp} F R(2F-3I)\le148+11(r-1),\qquad
R(z)=29z-100z^3-z^4+84z^5+25z^6.
$$
This gives another supporting inequality at the same extremal spectrum. That spectrum attains both bounds since $R(1)=37$ and $R(-1)=11$. Call [joint_frame.apply(s)](joint_frame.py) to add this inequality. No new coordinates are needed.

Use the eigenvalue groups from the [first polynomial](#a-sharp-seventh-degree-trace-inequality-for-two-tens). Call the eighteen entries in $[-2,11/10]$ the main entries, the next $r$ the exceptional entries, and the final nine the tail. With $v=v_1$, write $U$ for the three largest negative magnitudes among the main entries, padding with zeros, and $X$ for the sum of magnitudes of the exceptional entries. In addition to $v_1+v_2\ge x-1-e$ use
$$
X+\sum_{u\in U}u\ge r+v
$$
from [comparison (1)](SPECTRUM.md#two-ten-event-contexts). Put $L(z)=(3+z)(a+bz^2-R(z))$. It suffices to show
$$
\sum_z L(z)\ge 2\big(a(27+r)+b(3+r)-148-11(r-1)\big).
$$
All univariate estimates below are checked by `python3 -B -S check_joint_frame.py` using [rational polynomial substitution](check_joint_frame.py), including the intervals between evaluation points.

* **$x\le27/10$, $v\le1$.** Use $(a,b)=(40,31)$. The bounds on $[-2,1],[-27/10,-1],[-3,-1]$ are $231/2,120,-1/20$ respectively. Hence the sum is at least $18\cdot231/2+120r-9/20$.
* **$x\le27/10$, $v\ge1$.** Use $(87,76)$. On all main entries $L\ge261$. On $[-2,0]$ also $L(z)+28z\ge1299/5$, and on $[1,11/10]$ this improves to $449$. Use the improved estimate on the leading entry, and the negative-argument estimate on the three positions in $U$. For a padded zero use any remaining nonnegative entry, with $L\ge261>1299/5$ and no linear correction. On the exceptional entries $L(z)+28z\ge2759/10$, and on the tail $L\ge0$. This gives at least
  $14\cdot261+3\cdot1299/5+449+r\cdot2759/10+28r$
  by the comparison involving $U$.
* **$x\ge27/10$.** Use $(87,900)$. The main entries satisfy $L\ge261$ and $L(z)\ge6970\max(z,0)-3170$. Use the latter on the two leading entries. On $[-3,-27/10]$ we have $L(z)\ge6970(3+z)$, and on $[-2,-1]$ we have $L\ge1952$. Apply the first of these to $-x$ and the tail, the second to $-y$ if present. Since $v_1+v_2+3-x+e\ge2$, the result is at least
  $16\cdot261-2\cdot3170+2\cdot6970+1952(r-1)$.

The first two lower bounds exceed the required one. The third equals it. The equality example is for the spectral relaxation alone.

# The smallest cosine exceeds 1/50000

**Theorem.** In any positive GHZ realization with two tens, for any third size, every singular value of the overlap of the two tens is **strictly greater than $1/50000$**. Both fields and all dimensions are allowed. The proof uses a three-neighbor estimate and the parity of sign rows, with only elementary scalar comparisons. This improves the [first bound](TT_PRINCIPAL_BOTTOM.md) by a factor of eighty and exceeds the lower cutoff in [Theorem 3.48ai](../../exclusions/123-cosine-gap.md), which used three tens.

Use the notation and identities (1)–(3) of [the first argument](TT_PRINCIPAL_BOTTOM.md). In particular $K_i=\|\Pi_B g_i\|^2-3p_i$ in the first ten and the reversed expression in the second. All decimal constants are rational.

## What a row of degree three would require

Here is a local statement without any assumption on singular values. If an event $i$ has degree three toward the other ten and $\delta_i\le1/6$, then
$$
\boxed{\max_{j\in\{i\}\cup N_i}|K_j|>.00432.}
$$

To prove this, assume instead that all four absolute values are at most $.00432$. By Cauchy $Q_i m_i\ge p_i$. Thus
$$
K_i\ge p_i(1/m_i-3)\ge p_i\rho_i,\qquad
\rho_i\le .00432\cdot54/5<.047 .
$$
We record two inputs.

1. For a degree-three row $x$ let $P_x$ be the mass of all **other** rows containing its three neighbors in their lists. The [simplex inequality](SIMPLEX.md) with $k=3,\ x_{\rm parameter}=y=\lambda=6/5$ gives
   $$
   \frac{4152}{1625}(3-\rho_x)+\frac{493}{325}(1-\delta_x)
      +\frac{144}{169}\,9P_x\le9 . \tag{6}
   $$
   Indeed $g_B=2,g_C=18/13$ in that notation. Keep the $h=3$ contributions in the source context and drop all other nonnegative costs.
2. Any eight events of a ten have total deficit greater than $.066$. Within one parity group of size $m$ the [sign argument](TT_PRINCIPAL_TOP.md#the-six-missed-events-cannot-have-small-total-deficit) gives $\sum\sqrt{1-\delta_j}\le F(m)$ with $F(m)=\sqrt{(m+8)/9}+(m-1)\sqrt{8/9}$, including $F(0)=0$. This proof of the trace estimate requires no degree cap. Thus for eight events with total deficit $L$, concavity gives
   $$
   7+\sqrt{1-L}\le \sum\sqrt{1-\delta_j}\le 2F(4)<7+\sqrt{.934}.
   $$

Every $j\in N_i$ now has $\delta_j<.047$ and hence $p_j>.953/9$. Degree at most two would give $K_j\ge3p_j/2$ by Cauchy. Degree three gives $\rho_j\le K_j/p_j<.041$, so (6) at $j$ gives $\delta_j>.051$. Degree at least five gives $m_j\ge4/9$ and hence $p_j\le m_j(1-m_j)/(1+3m_j)\le20/189$ by the sector bound, forcing $\delta_j\ge1/21$. Indeed split the state into the two neighbor sectors and their orthogonal complement. The unit event has products of modulus $\sqrt{p_j}$ with the three components. With the first squared norm $m_j$, the reciprocals of the other two squared norms sum to at least $4/(1-m_j)$ by Cauchy, so Bessel gives the bound. All these alternatives are impossible.

Thus all three neighbors have degree four. By (2) in the first argument and $\|Sg_j\|^2=\delta_j$ we have
$$
p_j(1-\rho_j)\le\delta_j-K_j,\qquad
\sum_{j\in N_i}(1-\rho_j)<\frac{9}{.953}(.047+3\cdot.00432)<\frac56 .
$$
Every row of $i$'s ten not meeting all three appears at least once in this sum with its full deficit. Since $1-\delta_i\ge5/6$, some other row $z$ meets all three. By the eight-event input,
$$
9P_i\ge9p_z=1-\delta_z>\delta_i+.066.
$$
Now (6) at $i$ gives
$$
9>\frac{4152}{1625}(3-.047)+\frac{493}{325}(1-\delta_i)
      +\frac{144}{169}(\delta_i+.066)>9,
$$
where the last expression before the inequality is minimized at $\delta_i=1/6$ in the assumed interval. This proves the local claim.

## Sharper control of high degrees

Suppose now that some singular value $s\le 1/50000$. Put $w=\sqrt s<.004473$ and take $a,b,e_i$ from the first argument. In either orientation, $\sum e_i\le4s$, and (3), retaining the component along $b$, reads
$$
|K_i|\le s|a_i|\sqrt{\delta_i}+\sqrt{e_i}\sqrt{Q_i-p_i}.
$$
First use $Q_i\le1$, then $Q_i-p_i\le2/9+s+2w<.482^2$. This gives $|K_i|\le s+.964w<.00434$ and hence $Q_i-p_i\le2/9+.00434<.48^2$. We obtain $|K_i|\le s+.96w<.00432$. By the local claim, every degree-three event has $\delta_i>1/6$. The same follows at degrees one and two by $K_i\ge3p_i/2$. Thus $G_i>1$ at all low degrees in the notation of (1).

We use an elementary estimate for unit vectors $x,y$ and an orthogonal projection $P$:
$$
\big|\|Px\|^2-\|Py\|^2\big|\le\sqrt{1-|x^*y|^2}.
$$
Indeed $xx^*-yy^*$ has at most two nonzero eigenvalues, the two opposite signed square roots on the right, and $0\le P\le I$.

View $SB$ as a unit vector in Frobenius norm. Compare it with the unit vector in matrix space $Sv\,b^*/\|Sv\|$ for $v=Bb$. Their inner product has modulus $\|Sv\|\ge1-2s$. Projecting onto the columns in $N_i$ gives $|\|b_{N_i}\|^2-\rho_i|\le2w$. Next compare $B^*Sg_i/\|B^*Sg_i\|$ with $b$ using the same index projection. Multiplying by $\|B^*Sg_i\|^2\le\delta_i$ gives, also when that norm is zero,
$$
\sum_{j\in N_i}|D_{ij}|^2\le\delta_i\|b_{N_i}\|^2+\sqrt{\delta_i e_i}
\le\delta_i\rho_i+2w\delta_i+\sqrt{\delta_i e_i}.
$$

With $r_i=p_i+\delta_i=(1+8\delta_i)/9$, the high-degree bound (5) now reads
$$
G_i>\frac{37}{40}-
\frac{s|a_i|\sqrt{\delta_i}+.48\sqrt{e_i}+2w\delta_i+\sqrt{\delta_i e_i}}{r_i}.
$$
To sum the errors on a side, use
$$
\sum_i\frac{\delta_i}{r_i}\le5,\qquad
\frac{\delta_i}{r_i^2}\le81/32,\qquad 1/r_i\le9 .
$$
The first follows from concavity and $\sum\delta_i=1$, the second by $(1-8\delta_i)^2\ge0$. By Cauchy the total error on a side is at most
$$
9s+.48\cdot9\sqrt{40}\,w+10w+2\sqrt{810/32}\,w<1/4 .
$$
Therefore $\sum_i G_i>18$ over the two tens, contradicting (1).

Run `python3 -B -S tt_principal_floor.py` to verify the rational substitutions.

# At least 54 quantitatively positive two-step overlaps

Take two positive tens, over either field in any dimension, with the third context of arbitrary size. Write $T=\operatorname{Re}(A^*B)$ and $K=\operatorname{Re}(A^*CB)$ in the state phase, where $C$ is the third projection. Use the [centered determinant notation](TT_CENTERED.md) $u=\sqrt p$, $v=\sqrt q$. For each cell put
$$
t_{ij}=u_i v_j T_{ij},\qquad k_{ij}=u_i v_j K_{ij}.
$$
These are **state-weighted real parts**. Let $x_+=\max(0,x)$.

**Theorem.** For every binary mask $H$ with at least 47 ones,
$$
E=\sum_{H_{ij}=0}(t_{ij})_+ +2\sum_{H_{ij}=1}(k_{ij})_+ > 15\cdot10^{-6}.
$$
For exactly 46 ones and $E\le5\cdot10^{-7}$, all the degree and determinant conclusions of the [46-contact theorem](TT_CENTERED46.md) still hold for $H$.

In particular the 47 **smallest** entries of $((k_{ij})_+)$ sum to more than $7.5\cdot10^{-6}$. Take those positions and add every cell with $t_{ij}>0$, which adds no cost by triangle freedom. Thus **at least 54 entries** satisfy
$$
k_{ij}>\frac{15}{94\cdot10^6}.
$$
If the tens have 46 contacts even after a triangle-free extension, each of the 54 other entries individually exceeds $7.5\cdot10^{-6}$. Indeed choose those 46 contacts and the cell under test. A nonzero $K_{ij}$ requires a path through an individual third event.

## Paying for the changed cells

Let $F=2K-T$, a real contraction with $Fv=u$ and $F^\top u=v$. Write $E_i$ for the cost in a single row or column. On the selected entries of row $i$,
$$
\sum_{j:H_{ij}=1} F_{ij}v_j\le -u_i+E_i/u_i.
$$
This follows by using $Tv=u$ and bounding omitted direct terms and included two-step terms by their positive parts. On the complement the sum is at least $2u_i-E_i/u_i$. The column calculation is identical.

Assume $E\le e$, with $e$ the proposed threshold in the relevant case. By the [probability floor](TT_HIGH_STRICT.md), $p_i>2431/90000>e$, so both sets are nonempty. If $z$ is the selected neighbor mass, row Cauchy and $\|F_i\|\le1$ give
$$
1\ge(u_i-E_i/u_i)^2\left(\frac1z+\frac4{1-z}\right),
\qquad p_i\le f(z)+2E_i,\qquad
f(z)=\frac{z(1-z)}{1+3z}.
$$
A degree of nine gives $z\ge8/9$ by the original cap $q_j\le1/9$. This contradicts $f(z)\le f(8/9)<2431/90000-2e$. The scalar tests in the centered proofs add the nonpositive term $\lambda(p_i-f(z))$ before minimizing. It is now bounded above by $2\lambda E_i$. The two checkers verify $\lambda\le L_0$ with $L_0=9$ at 47 or more and $L_0=30$ at 46. Thus the loss over all twenty roots is at most $4L_0 e$.

## Paying for the trace error

Keep the weighted matrix $Y$, mass $M$, variance $V$ and centered block $L$ of the original proof. The trace pairing with $F$ is now at most $-1+E$, so the singular values of $L$ sum to at least $1+m'$ where $m'=M-E$. Its squared Frobenius norm is still $M-M^2-V$. Use
$$
8h^2=9(M-M^2-V)-(1+m')^2,\quad
\delta=E(1-2m')-E^2,\qquad
V=V(m',h)+\delta .
$$
Here $h$ is real by Cauchy. Since $M-M^2\le1/4$, $m'\le.50$. The original lower bound on $M$ less $e$ is greater than the corresponding lower box endpoint. The original upper endpoint $.17$ for $h$ also works since $V(m',.17)+e(1-2m')<0$ throughout. This uses monotonicity in $m'$ above $.35$.

Work in the original subdivision at $(m',h)$, say with $m'\in[l,r]$ and midpoint $m$. Use $a,b$ formed with $m'$ and $h$. The centered product proof now gives the factor
$$
18(a(1-M)-V/2)=Q(m',h)-18a E-9\delta
\ge Q(m',h)(1-ce),\qquad
c=\frac{2(1+r)+9(1-2l)}{\min_{\rm box}Q}.
$$
The logarithmic loss is at most $ce/(1-ce)$. In the scalar sum, the $B$ term changes by $2BE$ and the variance term changes in its argument by
$$
\delta+2(M-m)^2-2(m'-m)^2
=E(1-2m'+4(m'-m))+E^2.
$$
Thus the total loss against the original box margin is at most
$$
e\left(\frac c{1-ce}+2|B|+g(1-2l+2(r-l)+e)+4L_0\right).
$$
All the other sums, including the hinge inequality at 46, use the actual mask and are unchanged.

Run **python3 -B -S tt_centered_stable.py**. The [exact check](tt_centered_stable.py) verifies both sets of row tests and subtracts this cost on each box. All margins stay positive. Hence at 47 or more the complement determinant would exceed 320, impossible. At 46 the same determinant floor with the same degree costs follows, and the rest of the [46-contact proof](TT_CENTERED46.md) is purely binary.

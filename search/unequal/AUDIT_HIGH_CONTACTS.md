# A short check of the 47-contact input for degrees at most six

**Claim.** Take two ten-event contexts in a positive three-context GHZ
realization in any real or complex dimension. Suppose each event in
either ten has at most six neighbors in the opposite ten
in a triangle-free extension. Then there are at most 47 contacts
between the tens. The third context is unrestricted.

This verifies the contact cap used in the conditional rows of
[joint_counts.py](joint_counts.py) in [Theorem 1.19](JOINT_FIVE.md)
and [the higher-degree test](JOINT_HIGH.md). The maximum six in the
latter follows from missing four positions. The same proof applies to
the [four-unit bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three).
It avoids a check of the 2,398 matrices in [T3d](../check31/reports/tens.md)
and the [older flow certificates](UPPER_47.md). The
[46-contact theorem](TT_CENTERED.md) is stronger. We use its centered
determinant idea with a single scalar inequality and a weaker determinant
ceiling. Run `python3 -B -S audit_high_contacts.py` for the
[rational checks](audit_high_contacts.py). All decimal constants are exact.

## Determinant ceiling

Let $H$ be the binary contact matrix and $J$ the all-ones matrix.
Put $D=|\det(J-H)|$. We need only $D<339$. Border $J-2(J-H)$
with ones, obtaining a sign matrix of order eleven with determinant
of magnitude $1024D$. Switch signs of rows so all have even parity.
The row Gram now has diagonal 11 and other entries congruent to
$-1\pmod4$. If singular the bound holds.

For $n\le 9$ and $n=11$, maximize over all positive definite matrices
with these entry conditions. By the [duplication lemma](ORDER_ELEVEN.md#duplicating-rows-outside-a-fixed-principal-submatrix)
with no fixed part, the maximum equals
$$
B_n=\max_{p\vdash n}
\left(1-\sum_j\frac{p_j}{8+4p_j}\right)
8^{n-\#p}\prod_j(8+4p_j).
$$
Indeed, the checker verifies $B_n>64B_{n-2}$ for each of the indicated
orders $n\ge2$, starting from $B_0=1$, $B_1=11$. By induction the
small Schur-diagonal case cannot maximize, so the block form of that
lemma applies. The partitions give $B_{11}/1024^2=114688<339^2$.

## Centered determinant lower bound

Assume at least 48 contacts. In the notation of
[the centered determinant argument](TT_CENTERED.md#a-centered-determinant-bound)
write $Y=\operatorname{diag}(\sqrt p)H\operatorname{diag}(\sqrt q)$.
For an event in either ten use $p$ also for its individual probability,
$k$ for its degree and $z$ for the total probability of its neighbors in
the other ten. Put
$$
M=\sum_{ij} p_i H_{ij}q_j,\qquad V=\sum_{\text{20 events}}p(z-M)^2,\qquad
P=-\tfrac12\sum_{\text{20 events}}\log(10p).
$$
By the cap $9p\le1$, the deficits $1-9p$ sum to one on each side.
Expanding $81M$ in deficits gives $81M\ge48-6-6=36$.

For clarity, in orthonormal coordinates starting with $\sqrt p,\sqrt q$
write $Y$ in blocks $M,y^\top,x,L$. The cross matrix of the reflection
in the third span is a contraction splitting as $1\oplus F_0$ in
these coordinates. On the contacts it equals the negative overlap by
triangle freedom. Its trace pairing with $Y$ is therefore $-1$ by the
state sums. The nine singular values of $L$ have sum at least $1+M$
and squared sum $M-M^2-V$ since $V=\|x\|^2+\|y\|^2$.
Consequently
$$
8h^2=-10M^2+7M-1-9V,\qquad h\ge0
$$
defines a real $h$ by Cauchy, with $4/9\le M\le1/2$ and $0\le h<.131$.

The smallest singular value is at least $a=(1+M-8h)/9>0$ and their
product is at least $ab^8$, where $b=(1+M+h)/9$. Indeed rescale the
values down to sum $a+8b$, keeping squared sum at most $a^2+8b^2$.
Cauchy on the other eight gives the minimum bound. For $a<b$ interpolate
$\log$ quadratically at $a$ and doubly at $b$. The leading coefficient
is negative and the interpolation error is nonnegative on $[a,\infty)$
by the positive third derivative, giving the product bound after
summing. Equality of $a,b$ is immediate. The Schur complement of $-L$
in the weighted complement gives
$$
D\ge10^{10}e^P b^8(a(1-M)-V/2)=R(M,h)e^P,
\quad R=\frac{10^{10}}{18\cdot9^8} Q(1+M+h)^8,
\quad Q=3-7M+8(M+h)^2-16h,
$$
using $|y^\top L^{-1}x|\le V/(2a)$.

On the displayed rectangle $Q>.44$ since it increases with $M$ and
decreases with $h$. Also $R$ increases with $M$ and decreases with $h$.
Indeed its $h$ derivative has the sign of
$10(M+h)^2-16(M+h)+1+9M$, decreasing in $h$ and nonpositive at zero.
For $M\ge.471$ we have $h<.1$, so $R\ge R(.471,.1)>340$, and
$P\ge0$ by AM–GM. It remains to treat $M\le.471$.

## One scalar inequality

Each event has a neighbor by the state sum, so $1\le k\le6$. For a
single event put $s=10p$, $t=10z$, so $0<s\le10/9$ and
$10(k-1)/9\le t\le10k/9$. We claim
$$
-\tfrac12\log s+.026s(t-4.6)^2
\ge -.125(s-1)-.08s(t-4.6)+.075(t-ks)+.08(k-4.8)+.011 .
$$

Move all terms except $.011$ to the left, add
$\lambda(s-10/9)\le0$, and minimize over $s>0$. This gives the lower
bound
$$
\tfrac12(1+\log(2K))-.125-.075t-.08(k-4.8)-10\lambda/9,
\quad K=.026(t-4.6)^2+.08(t-4.6)+.125+.075k+\lambda .
$$
Here $K>0$ by completing the square. The derivative in $t$ has the
sign of $K'-.15K$, strictly increasing on the relevant intervals
since $.052-.15K'>0$. Thus the minimum lies in the indicated bracket
by the two endpoint signs or the domain boundary.

| $k$ | $\lambda$ | Bracket | Lower bound in millionths |
|---:|---:|---:|---:|
| 1 | .16 | $10/9$ | 302,005 |
| 2 | .16 | $20/9$ | 131,385 |
| 3 | .16 | $10/3$ | 38,871 |
| 4 | .043 | $[4.36,4.37]$ | 11,026 |
| 5 | 0 | $[4.47,4.48]$ | 12,938 |
| 6 | 0 | $50/9$ | 11,403 |

On each bracket take $K$ at its left end and $-.075t$ at its right.
Use $\log x\ge(x-1/x)/2$ for $0<x\le1$ and
$\log x\ge2(x-1)/(x+1)$ for $x\ge1$, both by differentiation.

Summing the claim, $\sum(t-ks)=0$ by counting from opposite ends,
$\sum k\ge96$, $\sum s=20$ and $\sum st=200M$. Therefore
$$
P\ge W=.22-16(M-.46)-26\big(V+2(M-.46)^2\big).
$$
Substitute $V=(-10M^2+7M-1-8h^2)/9$. For fixed $h$ the second
derivative in $M$ of $\log R+W$ is at most
$16/Q-416/9<0$. It suffices to check $M=4/9,.471$ on the whole
interval $0\le h\le.131$.

At each endpoint put $h=.131u$. Since $e^W\ge1+W+W^2/2+W^3/6$,
it suffices that the polynomial $R(1+W+W^2/2+W^3/6)=\sum_i c_i u^i$
exceed 339 on $[0,1]$. Its degree-16 Bernstein coefficients
$$
\beta_j=\sum_{i=0}^j c_i\binom ji/\binom{16}i
$$
have minima above $342.676$ and $344.837$ respectively by the
rational check. The polynomial is a convex combination of these
coefficients with weights $\binom{16}j u^j(1-u)^{16-j}$.
Thus $D>339$, a contradiction.

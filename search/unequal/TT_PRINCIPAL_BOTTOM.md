# A uniform lower singular-value bound for two tens

**Theorem.** In any positive three-context GHZ realization with two tens, every singular value of their overlap matrix satisfies
$$
\boxed{s>\frac{1}{4\,000\,000}.}
$$
The third context has arbitrary size. This holds in every dimension over either field. The proof gives a direct quantitative obstruction to even approaching a singular pair of tens. It uses no numerical tests or classification of trine planes.

[Theorem 3.48ai](../../exclusions/123-cosine-gap.md) gives a stronger numerical bound when all three sizes equal ten, using the rank of the third reduced projection. [Theorem 3.76](../../exclusions/13-pair-reduction.md) already excludes the exact eight-trine endpoint for the triples with two tens up to 32 events. The argument here needs neither size restriction.

[The sharper argument](TT_PRINCIPAL_FLOOR.md) below uses the same identities and improves the lower bound to $1/50000$.

## A deficit count and its target

Use the full isometries $A,B$ of the two tens with columns phased toward the unit state $\psi$. Write $g_i$ for an individual column, on either side. Use any triangle-free extension. At a row $i$ let
$$
p_i=|\psi^*g_i|^2,\quad \delta_i=1-9p_i,\quad
d_i=|N_i|,\quad m_i=\sum_{j\in N_i}p_j,\quad \rho_i=d_i-9m_i=\sum_{j\in N_i}\delta_j,
$$
with $N_i$ in the opposite ten. The deficits are nonnegative and sum to one on each side. In particular
$$
\boxed{\sum_{i\text{ on both sides}}G_i=18,\qquad
G_i=\rho_i+(9-d_i)\delta_i.} \tag{1}
$$
This follows by reversing the incidences. We will force $G_i\ge37/40$ up to errors with total less than $1/2$.

Let $\Pi_A,\Pi_B,\Pi_C$ be the full context projections. Write $J=\psi\psi^*$ and
$$
S=2(\Pi_A+\Pi_B+\Pi_C)-3I-3J,\qquad T=A^*B,\qquad D=A^*SB .
$$
Thus $S\psi=0$. On $g_i$ of $A$,
$$
Sg_i=2(\Pi_B+\Pi_C)g_i-g_i-3\sqrt{p_i}\psi .
$$
The two projected terms are orthogonal by triangle freedom, so the first three terms together have norm one and state product $3\sqrt{p_i}$. It follows that $\|Sg_i\|^2=\delta_i$, and similarly for $B$. In particular $\|SA\|_F^2=\|SB\|_F^2=1$.

For a row of $A$ write $Q_i=\|\Pi_Bg_i\|^2$, $K_i=Q_i-3p_i$. On a contact, $D_{ij}=T_{ij}-3\sqrt{p_i p_j}$ because the two events have disjoint support in $C$. Off the contacts $T_{ij}=0$. Thus the real product of the two rows of $D,T$ is $K_i$ by the state equation. Squaring on contacts gives
$$
\sum_{j\in N_i}|D_{ij}|^2=Q_i-6p_i+9p_im_i
=K_i+p_i(d_i-3-\rho_i). \tag{2}
$$

## If a cosine is small

Take a principal pair $u=Aa,v=Bb$ off the state, with $A^*v=sa$, $B^*u=sb$, $\|a\|=\|b\|=1$ and $0\le s\le1/4000000$. This includes the singular case by choosing unit left and right null vectors. Write $w=\sqrt s\le1/2000$. Since $Sv=(2\Pi_C-I)v+2s u$, we have $\|Sv\|\ge1-2s$. Consequently
$$
\|SB(I-bb^*)\|_F^2=1-\|Sv\|^2\le4s .
$$
In the event coordinates of $B$ put
$$
e_i=\|(I-bb^*)B^*Sg_i\|^2\quad(i\in A).
$$
By adjunction and projection $\sum_{i\in A} e_i\le4s$. The decomposition along $b$ and its orthogonal complement gives
$$
|K_i|\le s+\sqrt{e_i}\sqrt{Q_i-p_i}. \tag{3}
$$
Indeed $|b^* B^* g_i|=s|a_i|$ and $Sg_i$ is orthogonal to the state. First use $Q_i\le1$, then $Q_i-p_i=2p_i+K_i\le2/9+s+2w<1/4$. Thus $|K_i|\le s+w$.

For any set $N$ of opposite events with deficit sum $\rho$, restrict the columns of $SB$ to $N$. The component $Sv\,b^*$ differs from $SB$ there by Frobenius norm at most $2w$. Hence
$$
(1-2s)\|b_N\|\le\sqrt{\rho}+2w,\qquad
\|b_N\|^2\le\rho+5w.
$$
For the second inequality use $\|b_N\|\le1$ to get $\|b_N\|-\sqrt{\rho}\le2w+2s$ and multiply by the sum of the two norms, at most two. Restricting $B^*Sg_i$ to $N_i$ now yields
$$
\sum_{j\in N_i}|D_{ij}|^2\le
(\sqrt{\delta_i}\|b_{N_i}\|+\sqrt{e_i})^2
\le\delta_i\rho_i+5w\delta_i+2\sqrt{\delta_i e_i}+e_i. \tag{4}
$$

## High degrees

For $4\le d_i\le8$ (the upper bound follows from [no consecutive singletons](NO_CONSECUTIVE.md)), (2) and (4) imply
$$
G_i\ge(d_i-3)\frac{1-\delta_i}{1+8\delta_i}
 +(9-d_i)\delta_i
 -9\left(|K_i|+5w\delta_i+2\sqrt{\delta_i e_i}+e_i\right). \tag{5}
$$
Here $p_i+\delta_i=(1+8\delta_i)/9\ge1/9$. The first two terms total more than $37/40$. By affinity in degree it suffices to check degrees four and eight. After subtracting $37/40$ and multiplying by $40(1+8x)$ at $x=\delta_i$, the two expressions are
$$
1600x^2-136x+3,\qquad 320x^2-456x+163 ,
$$
both positive by their discriminants.

## Low degrees

Any three events of one ten have total deficit at least $1/162$. To see this, choose two of them $j,k$ with the same parity of degree towards the other ten. For each of these events take the signed state $W_j$ in the opposite ten with coefficients $+\sqrt{p_l}$ on its neighbors and $-\sqrt{p_l}$ elsewhere. Put $Z_j=(I-2\Pi_C)g_j$. Then $Z_j,Z_k$ are orthonormal, and $Z_j^* W_j=3\sqrt{p_j}$ by the state equation and disjointness of the projected supports at contacts. Thus $W_j$ has component of norm $\sqrt{\delta_j}$ orthogonal to $Z_j$. Projecting onto $Z_j$ and its complement gives
$$
1/9\le |W_j^*W_k|\le\sqrt{\delta_j}+\sqrt{\delta_k}.
$$
Indeed, nine times the product is $10-2|N_j\triangle N_k|$ minus a signed sum of opposite deficits. The first term is two modulo four and the signed sum lies in $[-1,1]$. Squaring proves the claim.

If $d_i\le3$, we therefore have $9m_i\le3-1/162$, also immediate for $d_i<3$. By Cauchy $Q_i m_i\ge p_i$ from the state equation, so
$$
K_i\ge p_i(1/m_i-3)\ge p_i/162 .
$$
If $\delta_i\le1/6$ this gives $K_i\ge5/(54\cdot162)>s+w$, contradicting (3). Otherwise $G_i\ge6\delta_i>1$.

## Contradiction

In (5) the errors summed over the high rows on one side are bounded above by
$$
9\left(10(s+w)+5w+4w+4s\right)
\le 9\left(19/2000+14/4000000\right)<1/4 .
$$
Here $\sum\sqrt{\delta_i e_i}\le2w$ by Cauchy. The same argument applies after interchanging the two tens. The sum in (1) is therefore greater than $20(37/40)-1/2=18$, a contradiction.

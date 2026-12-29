# A determinant cutoff for the sign matrix of two tens

**Theorem.** For any binary support $H$ between two tens as in
[the sign-rank theorem](TT_SIGN_RANK.md), with all the binary choices
allowed there and any size of third context,
$$
y=\frac{|\det(J-2H)|}{512}\ \ge\ 10 .
$$
Thus $|\det H|\ge4$ and $|\det(J-H)|\ge14$. This uses both tens,
over either field and in arbitrary dimension. It does not impose
any further conditions on degrees, probabilities or the third context.

The sign-rank theorem gives the latter two bounds from the first:
the determinants have opposite signs and ratio of magnitudes at most
four, with
$$
|\det(J-H)|=|\det H|+y .
$$
In particular $y$ is integral. All decimals below are exact.

## A weighted fourth moment

Write $\Sigma=J-2H$, $\delta_i=1-9p_i$ and $\epsilon_j=1-9q_j$.
These deficits are nonnegative and sum to one on each side.
For $Z=3\operatorname{diag}(\sqrt p)\Sigma\operatorname{diag}(\sqrt q)$
let $z_i$ be its ten singular values. By the sign-rank proof,
$$
\sum_i z_i^2=9,\qquad \sum_i z_i\ge9 ,
$$
since $Z$ has real Frobenius pairing nine with the contraction $F$.

Let $P=\Sigma\Sigma^\top$, $M=\Sigma\operatorname{diag}(q)\Sigma^\top$,
and $D_i=(81/16)\|M_{-i,-i}-I\|_F^2$ using the nine rows besides $i$.
Put $e(\delta)=\sum_i\delta_i^2$ and $v(\delta)=e(\delta)-1/10$.
Then
$$
\chi:=\sum_i z_i^4
=\sum_{i,k}(1-\delta_i)(1-\delta_k) M_{ik}^2
\ge 8+e(\delta)+\frac{16}{81}\sum_i\delta_i D_i . \tag{1}
$$
Indeed the diagonal contributes $8+e(\delta)$. Off the diagonal
$(1-\delta_i)(1-\delta_k)\ge\sum_{\ell\ne i,k}\delta_\ell$.

### Deletion bounds

For a fixed deleted row $i$, use the notation of the
[nine-row variance proof](TT_HIGH_FLOOR.md#the-weighted-second-moment).
On the ten columns the integer pair weights $k_{jl}$ are the squared
sign products after deletion, minus one and divided by eight.
Let $K$ be their sum, $d_j$ the weighted degrees, $m=\sum_j d_j\epsilon_j$
and $e=e(\epsilon)$. As in that proof we may truncate $K$ to ten,
decreasing weights and retaining $K-d_j\ge3$. Then $K$ is 8, 9 or 10
and the respective degree bounds $D$ are 4, 5 and 7. We obtain
$$
\begin{aligned}
D_i&\ge K-\tfrac12-m+5e+\sum_{j<l}k_{jl}\epsilon_j\epsilon_l\\
   &\ge K-\tfrac12-m+(5-D/2)e+\frac{m^2}{2K},\\
e&\ge\tfrac1{10}+\frac{(m-K/5)^2}{2KD-2K^2/5}.
\end{aligned}
$$
The second line uses Cauchy on $\epsilon_j+\epsilon_l$ with weights
$k_{jl}$. For the last line apply Cauchy to the centered degrees
and deficits, with $\sum d_j^2\le2KD$. Thus
$$
D_i+\frac{81}{16}e-v(\epsilon)
\ \ge\ K-\tfrac25-m+\frac{m^2}{2K}
 +\left(4+\frac{81}{16}-\frac D2\right)
 \left(\frac1{10}+\frac{(m-K/5)^2}{2KD-2K^2/5}\right).
$$
Minimizing this quadratic on the whole line gives

| $K$ | $D$ | Minimum |
| ---: | ---: | ---: |
| 8 | 4 | $752997/121120>6.21$ |
| 9 | 5 | $836261/124960>6.69$ |
| 10 | 7 | $184993/27040>6.81$ |

### How often can the low weights occur?

Let $E=\sum_{i<k}P_{ik}^2/4$, unchanged on transposing $\Sigma$
by the trace of the squared Gram matrix. Divide the rows according
to the parity of the number of minus signs, giving classes of
sizes $5\pm h$. Each same-class pair contributes at least one, since
its product is two modulo four. Thus $E\ge20+h^2$. Any pair above
its minimum contributes at least four extra units.

Suppose $E>21$. For any row deletion, before truncation, $2K$ is
the sum of the contributions **remaining** after deletion, by
equating the traces of the squared row and column Grams of the
nine-by-ten submatrix. If $h\ge2$ then $2K\ge16+h(h-1)\ge18$,
by counting same-class pairs. Otherwise fix any one pair with
extra contribution. Every deletion outside its two endpoints leaves
at least $16+4=20$. These two endpoints have combined deficit at most
$1/5+\sqrt{(8/5)v(\delta)}$ by centering their indicator and applying
Cauchy. By the table in either case,
$$
\sum_i\delta_i D_i+\tfrac{81}{16}e(\epsilon)
\ge 6.69-0.60\sqrt{1.6v(\delta)}+v(\epsilon).
$$
Average with the transposed version. By (1) in both directions,
$$
\frac{81}{16}(\chi-8)
\ \ge\ 6.69+\min_{v\ge0}\left(v-0.60\sqrt{1.6v}\right)
=6.546. \tag{2}
$$

## From moments to a determinant

Let $u$ be the smallest $z_i$, omitting that one from primed sums.
Then $\sum (z_i-1)^2\le1$ and $\sum'(z_i-1)^2\le r=2u-u^2$.
If $u\le0.0295$, then $\sqrt r<0.244$, so
$$
\chi-9=u^4-2u^2+\sum'(z_i^2-1)^2
\le 2.244^2 r < \frac{16}{81}(6.546)-1 .
$$
Thus for $E>21$ we have $u>0.0295$.

If $u<1/20$, every other $z_i$ exceeds $2/3$, so
$\log z_i\ge z_i-1-\tfrac34(z_i-1)^2$
by integrating the derivative of $\log z-z+1$. Then
$$
\log\prod{}'z_i\ \ge\ -u-\tfrac34r\ \ge\ -2.5u.
$$
Consequently $\prod z_i\ge u(1-2.5u)>0.0273$.
If $u\ge1/20$, use
$$
\log z\ge z-1-\tfrac52(z-1)^2\quad(z\ge1/20).
$$
The minimum slack occurs at $1/20$ or one by differentiation,
and $\log20<3$. Thus $\prod z_i\ge\exp(-3.5)>0.0273$.
Finally $\prod p_i,\prod q_j\le10^{-10}$ by AM–GM, so
$$
|\det\Sigma|=\frac{\prod z_i}{3^{10}\sqrt{\prod p_iq_i}}
>0.0273\cdot10^{10}/3^{10}>9\cdot512.
$$

## The low-variance case

If $E\le21$, the parity classes have sizes from four to six and
each pair has its minimum contribution. Thus $P$ splits into two
blocks of diagonal ten with all off-diagonals $\pm2$. Each block
of size at most five has least eigenvalue at least two by diagonal
dominance.

For a block of size six the quadratic form is
$2\sum_{i<j}(x_i+\sigma_{ij}x_j)^2$, with $\sigma_{ij}=P_{ij}/2$.
There must be a triangle whose three signs have positive product:
otherwise changing coordinate signs makes all signs negative,
giving a singular block contrary to the sign-rank theorem.
Change signs so all three are positive on that triangle. Write $a,b$
for the norms on and outside it in this block. Before the factor
of two, the internal terms contribute at least $a^2$ and the
crossing terms at least $3(a-b)^2$ by Cauchy. Their sum is at least
$(a^2+b^2)/4$ by completing the square.

All eigenvalues $\lambda$ of $P/10$ therefore satisfy $\lambda\ge1/20$.
Using the same log estimate, $\sum\lambda=10$, and
$\sum(\lambda-1)^2=8E/100$, we obtain
$$
|\det\Sigma|\ge10^5\exp(-E/10)\ge10^5\exp(-2.1)>9\cdot512 .
$$
This concludes the proof.

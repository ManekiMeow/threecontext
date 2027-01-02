# Dimension bounds for real Route A bases

Consider four orthonormal bases in $\mathbb{R}^d$. Join two vectors from different bases by an edge, called a *contact*, if their inner product is nonzero. Route A means this graph has no $K_4$. Equivalently, every choice of one vector from each basis contains an orthogonal pair.

**Theorem 1.** Under Route A, if the absolute value of every nonzero cross-basis inner product is the same, then $d\ge 32$. In the case of modulus $1/4$, every vector lies on an edge having at most ten common neighbours in the other two bases combined.

**Theorem 2.** For Route A, suppose each basis is obtained from the same binary Walsh basis by multiplying the coordinates by arbitrary signs fixed for that basis. Then the minimum is exactly $64$. The proof does not assume equal overlap magnitudes.

The [unrestricted minimum](../guide.md) for real or complex bases remains open.

## Common-neighbour counts

For Theorem 1, write the common modulus as $1/\ell$, with $\ell>0$. By Parseval each vector has $k=\ell^2$ neighbours in each other basis. For any edge $e=xy$ choose signs so that $\langle x,y\rangle=1/\ell$. Let $h_e,j_e$ count its common neighbours in the two remaining bases, respectively. Expansion of $\langle x,y\rangle$ in the first of these bases gives

$$
\ell=\sum_{t\text{ common in the first basis}}
\operatorname{sgn}(\langle x,t\rangle\langle t,y\rangle).
$$

Thus $\ell$ is an integer, and both counts are at least $\ell$ and congruent to $\ell$ modulo two.

The two common-neighbour sets together form an orthonormal set, since any contact across them would complete a $K_4$. Let $\Pi_e$ project onto their span. Expanding in each basis gives

$$
\|\Pi_e x\|^2=\|\Pi_e y\|^2=(h_e+j_e)/k,\qquad
\langle \Pi_e x,\Pi_e y\rangle=2/\ell.
$$

Consequently

$$
0\le \|(I-\Pi_e)(x+y)\|^2
=2\left(1-\frac{h_e+j_e}{k}-\frac1\ell\right).
$$

In particular
$$
2\ell\le h_e+j_e\le k-\ell,
\tag{1}
$$
so $\ell\ge 3$. Call an edge saturated when the upper bound is attained. If every neighbour of $x$ has its sign chosen to have positive overlap with $x$, saturation gives the exact vector identity

$$
x+y=\Pi_e(x+y)
=\frac2\ell\sum_{\substack{t\text{ common to }x,y\\\langle t,y\rangle>0}} t.
\tag{2}
$$

**Eliminating $\ell=3$.** For $\ell=3$ every edge is saturated and $h_e=j_e=3$. In either of the other bases choose a neighbour $z$ of $x$ orthogonal to $y$, possible since $9>3$. Taking the inner product of (2) with $z$ gives $1/3$ on the left. On the right each term is $0$ or $\pm 2/9$, since $z$ is absent from the sum and the terms in its own basis are orthogonal to it. This is impossible.

## Counting triangles around a root

For a triangle $T$ let $u_T$ be the sum of its three pairwise common-neighbour counts in the fourth basis. Each vertex of $T$ has $k$ neighbours in that basis and the three supports have empty triple intersection. Their union has size $3k-u_T$, so $u_T\ge 3k-d$.

An edge $e$ belongs to $h_e+j_e$ triangles and contributes $h_ej_e+j_eh_e$ to the sum of $u_T$ over all triangles. Since every triangle has three edges, the mean satisfies

$$
3k-d\ \le\ \overline u
=\frac{6\sum_e h_ej_e}{\sum_e(h_e+j_e)}
\ \le\ \frac32(k-\ell).
\tag{3}
$$

The last inequality uses $4h_ej_e\le (h_e+j_e)^2\le (k-\ell)(h_e+j_e)$ termwise. Equality requires $h_e=j_e=(k-\ell)/2$ on every edge, since every edge lies on a triangle.

If $\ell\ge5$ then $d\ge 3(k+\ell)/2\ge45$. It remains to consider $\ell=4$, so $k=16$. If $d\le31$, each $u_T$ is at least $48-31=17$ and even, hence at least 18. The upper bound in (3) is 18. Therefore $h_e=j_e=6$ on every edge. The next step excludes even a single root whose incident edges are all saturated.

### A matrix identity at one root

Suppose all edges incident to a root $x$ have $h_e+j_e=12$. Choose signs so the 48 neighbours of $x$ have inner product $1/4$ with $x$. Partition them into three ordered blocks $B,C,D$ of size 16 according to their basis. Use cyclic orientation $B\to C\to D\to B$. Define $48\times48$ zero-one matrices $P,N$ supported only in those three forward blocks. For a forward pair $y,t$ put

$$
P_{yt}=\mathbf{1}_{\langle y,t\rangle=1/4},
\qquad N_{yt}=\mathbf{1}_{\langle y,t\rangle=-1/4}.
$$

Let $S=P-N$, and let $J'$ have all ones in the three reverse blocks and zeros elsewhere. In either other block the signed count of neighbours of $y$ is 4 by the expansion of $\langle x,y\rangle$. Thus, writing $\mathbf{u}$ for the all-ones vector,

$$
S\mathbf{u}=S^\top\mathbf{u}=4\mathbf{u}.
\tag{4}
$$

We claim the following identity for the two possible orders of the matrix product.
$$
PS=SP=2(J'-P^\top-N^\top).
\tag{5}
$$
For a reverse pair $y,z$, the intermediate index $t$ in $(PS)_{yz}$ lies in the third block. For instance, if $y\in B$ and $z\in D$, then $t\in C$. If $y,z$ are adjacent then there is no such two-step path, since $x,y,z,t$ would form a $K_4$. If $y,z$ are orthogonal, take (2) for $x,y$ and pair it with $z$. The terms from the block of $z$ contribute zero because $z$ is not a common neighbour of $x,y$. The remaining terms give
$$
\tfrac14=\langle x+y,z\rangle=\tfrac18(PS)_{yz}.
$$
Using (2) for $x,z$ and pairing with $y$ instead selects the positive contacts on the second step of the path. This proves the same statement for $(SP)_{yz}$. Outside the reverse blocks both products vanish. This proves (5).

## Why equality is impossible

We allow both $6+6$ and $4+8$ splits here, as Theorem 2 needs the result in dimension 32.

Since each vertex has twelve contacts in total across its two other blocks and signed total eight by (4), it has exactly two negative contacts in total. Put
$$
v=N\mathbf{u}-\mathbf{u},\qquad N^\top\mathbf{u}=\mathbf{u}-v.
$$
The sum of $v$ over a block is the negative of its sum over the next block, by counting negative edges between them. The cycle has odd length, so all three sums are zero and $J'v=0$.

Equation (5) gives $PS=SP$, hence $NS=SN$ because $N=P-S$. Thus $S v=4v$ by (4). The transposed commutation and $N^\top\mathbf{u}=\mathbf{u}-v$ give $S^\top v=4v$. Apply (5) to $v$ with $P=S+N$ to obtain
$$
16v+4Nv=-8v-4N^\top v,\qquad
(N+N^\top)v=-6v.
$$
The nonnegative matrix $N+N^\top$ has row sums two, so its spectral radius is at most two. Therefore $v=0$. Each row and column of $N$ contains exactly one 1, making $N$ a permutation matrix. By (4), $P$ has every row and column sum equal to five.

### A spectral contradiction

We now know $PN=NP$ and $N^\top=N^{-1}$. Also $PJ'=J'P$, since both products have diagonal blocks equal to five times the all-ones matrix of order 16 and all other blocks zero. Since $P$ commutes with $PS$, equation (5) then forces $PP^\top=P^\top P$. Thus $P$ is normal. Now $Q=N^\top P$ is block diagonal, commutes with $N$, and is normal since $QQ^\top=N^\top PP^\top N=PP^\top=P^\top P=Q^\top Q$.

Let $U$ be the three-dimensional space of blockwise constant vectors, and let $W=U^\perp$. Both subspaces are invariant under $P,N$ and their transposes, by constant row and column sums in each forward block. We have $Q|_U=5I$ and $J'|_W=0$. Substituting $P=NQ$ and $S=N(Q-I)$ into (5) on $W$ gives

$$
N^2(Q^2-Q)=-2(Q^\top+I)N^\top,\qquad
Q^2-Q=-2N^{-3}(Q^\top+I).
\tag{6}
$$

Over the complexification of $W$ the commuting normal matrices $Q,N$ have a common orthonormal eigenbasis. For a pair of eigenvalues $q,n$ we have $|n|=1$ and $Q^\top$ acts by $\overline q$ on the same vector. With $\rho=|q|^2$, taking squared absolute values in (6) gives $\rho(\rho+1-2\operatorname{Re}q)=4(\rho+1+2\operatorname{Re}q)$, or equivalently
$$
2\operatorname{Re}q
=\frac{(\rho-4)(\rho+1)}{\rho+4}
=\rho-7+\frac{24}{\rho+4}.
\tag{7}
$$

There are 45 eigenvalues on $W$, counted with multiplicity. On the full space $\operatorname{tr}Q=\operatorname{tr}(N^\top P)=0$ because $P,N$ have disjoint support, and $\operatorname{tr}(Q^\top Q)=\operatorname{tr}(P^\top P)=48\cdot5=240$. Subtracting the three eigenvalues 5 on $U$ yields
$$
\sum_W q=-15,\qquad \sum_W \rho=240-75=165.
$$
Now (7) and Cauchy–Schwarz imply
$$
-30=165-7\cdot45+24\sum_W\frac1{\rho+4}
\ \ge\ -150+\frac{24\cdot45^2}{165+4\cdot45}
=-\frac{210}{23}>-30.
$$
No root can have all its incident edges saturated. By parity, each root has an edge with $h_e+j_e\le10$. This proves Theorem 1. $\square$

## The real binary Walsh family

Let $G=\mathbb{F}_2^n$ and $d=2^n$. In Theorem 2 the four bases consist of
$$
v_{i,a}(x)=d^{-1/2}g_i(x)(-1)^{a\cdot x},\qquad
a,x\in G,\quad i=1,2,3,4,\quad g_i:G\longrightarrow\{-1,1\}.
$$
We allow a common orthogonal change of coordinates, including permutations. The [dimension-64 construction](README.md) has this form. In its notation, change coordinates from $(x,u)$ to $(x,\pi(u))$. The vector labels $(a,b)$ then index Walsh characters, and the remaining factor $(-1)^{x\cdot(m\odot u)+\eta_m u_1}$ depends only on the coordinate and the basis $m$. This proves the upper bound.

### Two bounds without any Walsh assumption

For Route A, the modulus $s$ of any cross overlap is at most $1/3$. Choose signs on the vectors $v,w$ of an edge so
their inner product is $s>0$. Their common neighbours in both remaining
bases form an orthonormal family with projection $P$. Expansion in
the two bases gives $\langle v,Pw\rangle=2s$. The unused projection
gives $-s$. Cauchy–Schwarz on the two orthogonal projections gives $3s\le\|Pv\|\|Pw\|+\|(I-P)v\|\|(I-P)w\|\le1$.

Every ray has at most $d-8$ contacts in any one other basis. Take a ray $x$
and let $A,B,C$ project onto the spans of its contacts in the three
other bases. Their ranges contain $x$, but $\operatorname{tr}(ABC)=0$
because every triangle in its neighbourhood would give a transversal.
On $x^\perp$ the restricted projections satisfy
$\operatorname{tr}(ABC)=-1$. The self-adjoint operator
$T=(AB+BA)/2$ obeys $T\ge-I/8$ by
$2T=(A+B)^2-(A+B)$. It is nonnegative on the range of $A$ as a
quadratic form. Thus the negative eigenspace meets the range of $A$ only at zero, and its dimension is at most
$d-\operatorname{rank}A_{\mathrm{orig}}$. Since $0\le C\le I$, each negative eigenvalue contributes at worst $-1/8$ to $\operatorname{tr}(CT)=-1$. This requires at least eight missing contacts. Each support also has size
at least nine by the overlap cap and normalization. Hence $d\ge17$.

### Dimension 32 forces a common modulus

The only power of two left below $64$ is $32$. Fix two bases and write $F=g_i g_j$, and let $W(t)=\sum_x F(x)(-1)^{t\cdot x}$.
The overlap at labels $a,b$ is $W(a+b)/32$. Hence at most 24 coefficients
are nonzero, and $|W(t)|\le10$. All $W(t)$ are congruent modulo four by the identity below. Since at least one coefficient vanishes, all are divisible by four.
Thus the only nonzero magnitudes are $4$ and $8$. If they occur $a$ and $b$ times, respectively, then Parseval gives
$$
16a+64b=32^2,\qquad a+b\le24,
$$
so $a\le10$. To exclude a small positive $a$, separate out the negative set of $F$ in the character sum. The result is
$$
 W(t)=W(0)-32\mathbf{1}_{t\ne0}
       +4\sum_{x:F(x)=-1}\mathbf{1}_{t\cdot x=1}.
$$
Thus $W(t)/4$ modulo two is affine linear. Its number of ones is precisely $a$. A nonconstant affine function on five bits is balanced, so the possible counts are 0, 16 and 32.
It follows that $a=0$, $b=16$. All cross supports have size 16 and nonzero
overlaps have magnitude $1/4$.

## Fourier correlations force equality

For each pair define $s_{ij}(t)=W(t)^2/32-1$, using the corresponding transform $W$. This sign is balanced.
It is $+1$ precisely on contacts. With normalized Fourier transforms,
$c_{ij}(u)=\mathbb{E}_t\,s_{ij}(t)(-1)^{t\cdot u}$ vanishes at zero and, for $u\ne0$,
$$
 c_{ij}(u)=\mathbb{E}_x F(x)F(x+u)
           =\mathbb{E}_x D_u g_i(x) D_u g_j(x),
 \qquad D_u g(x)=g(x)g(x+u).
$$
This follows by expanding $W(t)^2$ in the Fourier average. Orthogonality of characters leaves just those ordered pairs of inputs whose sum is $u$.

All $c_{ij}(u)$ are multiples of $1/4$. Indeed $W(0)$ is a
multiple of eight, hence the negative set of $F$ has size divisible
by four. In the 16 pairs $\{x,x+u\}$ an even number must have opposite
signs. If $m$ pairs have opposite signs, the autocorrelation is $1-4m/32$ with $m$ even.

For any triple of bases, write $c_1,c_2,c_3$ for these three
coefficients at the same frequency. If $c_1 c_2 c_3<0$, then
$|c_1|+|c_2|+|c_3|\le1$. Indeed the three signs whose expectations
give the $c_i$ have pointwise product $1$. Multiplying them by the
signs of their expectations gives product $-1$, so their sum is
at most one. A negative product thus has magnitudes either
$(1/4,1/4,1/4)$ or $(1/4,1/4,1/2)$, up to order.

In both cases the ratio
$|c_1 c_2 c_3|/(c_1^2+c_2^2+c_3^2)$ is $1/12$.
Hence in all cases
$$
 c_1 c_2 c_3\ \ge\ -\tfrac1{12}(c_1^2+c_2^2+c_3^2).
$$
For independent uniform $x_i\in G$, set
$X_{ij}=s_{ij}(x_i+x_j)$ and $T_{ijk}=X_{ij}X_{ik}X_{jk}$.
In the Fourier expansion the expectation vanishes unless all three frequencies agree. Each spectrum has squared norm one by Parseval. Hence
$$
\mathbb{E} T_{ijk}=\sum_u c_{ij}(u)c_{ik}(u)c_{jk}(u)\ge-1/4.
$$

### The incompatible triangle counts

On each triple of bases the probability that three independent uniform labels form a triangle is
$$
\frac18\mathbb{E}\big[(1+X_{ij})(1+X_{ik})(1+X_{jk})\big]
=\frac18(1+\mathbb{E} T_{ijk})\ \ge\ \frac{3}{32}.
$$
Indeed any two of the three label sums are independent and uniform, so the single and pair terms in the expansion vanish. Let $L$ be the total number of triangles. The probability bound holds on all four triples of bases. There are $6\cdot32\cdot16$ edges and (1) puts each edge in at most twelve triangles. Thus
$$
12\,288=4\cdot32^3\cdot\frac{3}{32}\ \le L
\le\ \frac{6\cdot32\cdot16\cdot12}{3}=12\,288.
$$
Equality requires $h_e+j_e=12$ on every edge. Theorem 1 gives an edge with $h_e+j_e\le10$ at every root, a contradiction. This proves Theorem 2. $\square$

## A target beyond Walsh bases

For arbitrary real Route A bases in dimension 32 with overlaps $0,\pm1/4$, at least $128/2=64$ distinct edges must lose at least two triangles each. So $3L\le 36\,864-128$. Also $L$ is even, since $3L=\sum_e(h_e+j_e)$ is even. This gives **at most 12,244 triangles**. A lower bound above this number for such a configuration, without Walsh symmetry, would rule out this next case.

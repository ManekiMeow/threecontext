# How many orthogonal pairs does Route A force?

Consider four orthonormal bases in $\mathbb C^d$. Join two rays from different bases if their inner product is nonzero. Call these pairs contacts. Route A means this contact graph has no $K_4$, so there is no pairwise nonorthogonal transversal. All counts below use unordered pairs and exclude pairs within one basis.

Let $m$ count contacts, $N_\perp=6d^2-m$ count orthogonal cross pairs, and $s_e$ be the absolute overlap on contact $e$. Define
$$
X=\sum_e s_e(1-3s_e)=\sum_e s_e-18d.
$$
The second equality uses $\sum_e s_e^2=6d$. Here are two bounds, with no symmetry, equal-magnitude or reality assumption.

**First bound.** In every dimension we have
$$
m+\frac79 X\le4d^2-14d,\qquad X>\frac25 d.
\tag{1}
$$
In particular $N_\perp>2d^2+(14+14/45)d$. Equivalently, if $\bar n$ is the mean number of contacts per ray, then $d>\bar n/2+161/45$.

**Second bound.** For $d\ge21$ the following inequality is especially useful near the lower end.
$$
m+\left(\frac6{25}-\frac{d-21}{6}\right)X\le4d^2-18d.
\tag{2}
$$

These bounds still leave the [unrestricted minimum](../../RESULTS.md) between 21 and 64. They improve the necessary contact counts.

| Dimension | Upper bound on contacts | Lower bound on cross orthogonal pairs | Necessary neighbourhoods |
|---:|---:|---:|---|
| 21 | 1,383 | 1,263 | At least three rays with 31 or 32 contacts each |
| 22 | 1,539 | 1,365 | Some ray with at most 34 contacts |

For $d=21$, (2) gives $m<1386-2.016$. There are 84 rays and $33\cdot84-2m\ge6$. Each neighbourhood consists of the contacts with a fixed ray in the three other bases. Each of these three sets spans the ray, and there is no triangle across them. Thus this is a three-context GHZ paradox. By the project's computer-assisted 31-event lower bound, a ray can contribute at most two to the deficit from 33. At least three rays are required. The neighbourhoods could be isomorphic. For $d=22$ the coefficient of $X$ is $11/150>0$, so $m<1540$ and the mean degree is below 35.

## Why totals can miss a dimension obstruction

Consider an abstract graph on four parts $A,B,C,D$ of size 21. In each part label the vertices by $(c,t)\in\mathbb Z_3\times\mathbb Z_7$. Put no contacts inside any part. Across parts, vertices $(c,t),(c',t')$ contact if $c\ne c'$ and $t'-t\in\{0,\pm1,\pm2\}$. Between $A,B$ and between $C,D$ add the pairs with $c'-c=1$ and $t'-t=3$, orienting each added edge in that order. Treat all edges as undirected.

Every vertex has 10, 10 and 11 contacts in the other parts. There are 1,302 contacts and 1,344 cross orthogonal pairs. A contacting four-tuple would require four distinct colours. Moreover each contact has at least three common neighbours in each remaining part. On the third colour, two sets of at least five positions among seven intersect in at least three.

Yet each colour class consists of 28 mutually orthogonal vertices, impossible in dimension 21. The graph passes the pair totals and the triangle extension test. It fails the clique bound, so it only tests what can be inferred from those counts alone. See the [graph check](example.py).

## Common neighbours and the global trace count

For a contact $e=xy$ the common neighbours in both remaining bases form an orthonormal family. Any cross contact within that family would give a $K_4$. If $P$ projects onto their span, expanding the inner product in each remaining basis gives
$$
\langle x,Py\rangle=2\langle x,y\rangle,\qquad
\langle x,(I-P)y\rangle=-\langle x,y\rangle.
$$
Cauchy–Schwarz and the arithmetic-geometric mean inequality therefore yield
$$
2s_e\le r_e:=\tfrac12(\|Px\|^2+\|Py\|^2)\le1-s_e.
\tag{3}
$$
In particular $s_e\le1/3$, so every support in another basis has at least nine entries.

At a root $x$, take $A,B,C$ to be the projections onto its three neighbourhood parts. Write $n_x$ for the sum of their ranks and $S_x=\operatorname{tr}(AB+AC+BC)$. Since there are no triangles in the neighbourhood, $\operatorname{tr}(ABC)=0$. Counting the three squared edge moduli on each triangle gives
$$
\sum_x n_x=2m,\qquad \sum_x S_x=\sum_e r_e\le m-18d-X.
\tag{4}
$$
For each contact triangle $T=xyz$ let $u_T$ be the size of the union of its three supports in the fourth basis. Write $\delta_T=d-u_T$ and $t_T=\operatorname{Re}(\langle x,y\rangle\langle y,z\rangle\langle z,x\rangle)$. Expanding $\operatorname{Re}\operatorname{tr}((I-A)(I-B)(I-C))=d-n_x+S_x$ and summing over roots gives the [global triangle count](../triangle_count.md)
$$
\sum_T\delta_T t_T=4d^2-2m+\sum_x S_x\le4d^2-m-18d-X.
\tag{5}
$$
The task is to bound negative contributions on the left.

## Proof of (1)

For any three orthogonal projections $A,B,C$ in dimension $d$,
$$
7S-8n+9d-6\operatorname{Re}\operatorname{tr}(ABC)\ge0,
$$
where $S,n$ are the pair trace sum and rank sum. Indeed let $D=A+B$. Since $AB+BA=D^2-D$, the left side equals
$$
\operatorname{tr}\left(\tfrac72(D^2-D)-8D+9I\right)
+\operatorname{tr} C(-3D^2+10D-8I).
$$
In a $D$-eigenbasis the diagonal entries of $C$ lie in $[0,1]$. Each eigenvalue $t$ of $D$ contributes at least
$$
b(t)=\tfrac72(t^2-t)-8t+9+\min(0,-3t^2+10t-8).
$$
At $t=0,1,2$ this gives $1,0,0$. The other eigenvalues occur in pairs $1\pm u$ for $0<u<1$. Indeed $A-B$ anticommutes with $D-I$ and $(A-B)^2=I-(D-I)^2$, so it interchanges these eigenspaces invertibly. Directly
$$
b(1-u)+b(1+u)=
\begin{cases}
u^2&u\le1/3,\\
(2u-1)^2&u\ge1/3.
\end{cases}
$$
Summing the projection inequality over roots and using (4) gives
$0\le 7(m-18d-X)-16m+36d^2$, which proves the first inequality of (1).
The [concentration lemma](concentration.md) proves the second by showing that at every root the sum of the three scaled row excesses exceeds $3/5$. It uses the [simplex estimate](../../search/unequal/SIMPLEX.md) from the project with three selected neighbours. The four numerical cases are checked in rational arithmetic by [check.py](check.py).

## Proof of (2)

Use the scaled modulus $a=3s_e\in(0,1]$. In a triangle write $a,b,c$ for its three scaled moduli and $\theta_T=27t_T$. Put $\theta_T^-=\max(0,-\theta_T)$ and $W_T=\frac12\sum_{\mathrm{cyc}}a(b-c)^2$. Write $W=\sum_T W_T$.

A flag consists of an edge $e$ and one of the two remaining bases $F$. Sum over common neighbours in $F$, writing $b,c$ for the other two scaled moduli. Set
$$
G_{e,F}=\sum\frac{b^2+c^2}{2},\qquad z_{e,F}=G_{e,F}-3a,\qquad Z_e=9(1-a).
$$
Expansion in $F$ gives $\sum\theta_T=3a^2$, and $G_{e,F}\ge\sum bc\ge3a$. Thus $z_{e,F}\ge0$. By (3) the two values $z_1,z_2$ at an edge sum to at most $Z_e$. In particular
$$
27X=\sum_e a Z_e\ge\sum_{e,F}a z_{e,F}
=W+3\sum_T(abc-\theta_T)\ge W+6\sum_T\theta_T^- .
\tag{6}
$$
On each flag separately $2\sum_T\theta_T^-\le a z_{e,F}$.

### How the fourth basis constrains a triangle

At flag $(e,F)$ let $i\le j$ be the two support sizes in $F$, and $h$ the size of their intersection. Give the flag the nonnegative weight $w$ in the following table. Entries list $10w$ in increasing order of $h$, starting at the displayed first value. Every omitted case has weight zero.

| $i,j$ | First $h$ | Values of $10w$ |
|---|---:|---|
| 9,9 | 2 | 5, 5, 30, 30, 50, 20 |
| 9,10 | 3 | 4, 15, 30, 40, 21 |
| 9,11 | 4 | 3, 24, 31, 22 |
| 9,12 | 5 | 10, 28, 15 |
| 9,13 | 6 | 21, 4 |
| 9,14 | 7 | 13 |
| 10,10 | 4 | 2, 20, 30, 22 |
| 10,11 | 5 | 7, 21, 23 |
| 10,12 | 6 | 14, 16 |
| 10,13 | 7 | 5 |
| 11,11 | 6 | 16, 24 |
| 11,12 | 7 | 17 |

For a triangle $T$ in the other three bases, these weights obey
$$
3(17-u_T)_+\le \sum_{e\subset T}w_{e,F}.
\tag{7}
$$
To check this, we need only $u_T\le16$. No position of $F$ lies in all three supports. Thus their sizes sum to at most 32, so each size lies between 9 and 14. Each pair intersection is at least $9+9-16=2$ and at most $16-9=7$, since it misses the third support. The two intersections within each support are disjoint. Subtract the three intersection sizes from the three support sizes to obtain the union size. The checker enumerates all 120 cases with ordered sizes.

### The cost of a large intersection

For a listed flag let $x=9+h-i$, $y=9+h-j$, $g=(x+y)/2$. The common entries carry at least $x,y$ units of squared scaled modulus at their endpoints, since each exclusive entry carries at most one. Hence $z_{e,F}\ge(g-3a)_+$. Define
$$
B_{e,F}=\tfrac12\sum_{r\in(x,y)}r
\left(\sqrt{(x+y-h)/r}-a\right)_+^2
$$
with both terms included if $x=y$. Set $g=B_{e,F}=0$ at unlisted flags. We have
$$
W\ge \sum_{e,F}B_{e,F}.
\tag{8}
$$
In fact, allocate $\frac12[b(c-a)_+^2+c(b-a)_+^2]$ to the edge of scaled modulus $a$ on that triangle. Over all three edges this sums exactly to $W_T$. For the first term use $b\ge b^2$ and Jensen with weights $b^2$ and convex function $t\mapsto(\sqrt t-a)_+^2$. If $L=\sum b^2\ge x$ and $\sum c^2\ge y$, then $\sum b^2c^2\ge L+y-h$. Consequently
$$
\sum b(c-a)_+^2\ge L\left(\sqrt{1-(h-y)/L}-a\right)_+^2
\ge x\left(\sqrt{(x+y-h)/x}-a\right)_+^2.
$$
Interchange the endpoints for the second term.

For each edge the following two-flag inequality holds.
$$
a(w_1 z_2+w_2 z_1)\le \tfrac{14}{25}a Z_e+4(B_1+B_2).
\tag{9}
$$
Here is the exact finite check in [check.py](check.py). Order the flags so $w_1\ge w_2$. The left side is maximized at $z_1=(g_1-3a)_+$ and $z_2=Z_e-z_1$, provided both lower bounds fit. Round each square root in $B$ down to the nearest thousandth, weakening the right side. Split $[0,1]$ at those rounded roots and at $g_i/3$. Intersect each interval with feasibility $(g_1-3a)_++(g_2-3a)_+\le Z_e$. The difference of the two sides is quadratic on each interval. Testing its endpoints and any interior convex minimum proves (9). All 630 unordered pairs, including the zero weight type, are tested.

### Summation

For every triangle $\delta_T\le d-17+(17-u_T)_+$. The weight in (7) uses the fourth basis, whereas the triangle occurs on the opposite flag of the edge. Thus (6) through (9) give
$$
\begin{aligned}
27\sum_T\delta_T(-t_T)_+
&\le \frac{d-17}{6}(27X-W)+
  \frac16\sum_e a(w_1z_2+w_2z_1)\\
&\le \frac{d-17}{6}(27X-W)+
  \frac16\left(\tfrac{14}{25}\,27X+4W\right)\\
&\le \frac{d-17+14/25}{6}\,27X .
\end{aligned}
$$
The last step uses $d\ge21$. Substitution in (5) proves (2).

## Verification and further local information

Run the following commands in this directory with Python 3.10 or later. They use only standard-library integer and rational operations.

    python -BS example.py
    python -BS check.py
    python -BS exclusive.py

The last checker concerns a separate [local orthogonality bound](exclusive.md). Between any two other neighbourhood parts of any root there are at least 46 orthogonal pairs. It is independent of the two global bounds. The table of exact certificates accompanies the checker.

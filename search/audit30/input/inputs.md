# The local inputs to the ten-event exclusion

**Result.** The setting in A and all seven local facts B1–B7 follow from the three-context hypotheses. The proof below needs no spectral estimate, no restriction on dimension and no conclusion of the averaged infeasibility argument. It applies over both the real and complex fields.

The table covers both manual review and [audit_inputs.py](audit_inputs.py). The program reads the cap table, path data, note 33 and both Hall matrix files. The remaining proof notes were reviewed by hand.

| Revision | Material checked |
|---|---|
| `fead2246ba3df19a50d32b49069a981c6b6677e8` | `exclusions/01-basic-bounds.md`, `04-support-structure.md`, `13-pair-reduction.md`, the path multipliers in `search/minimality_work/round6/d19/cert_path.json` and the cap table in `search/minimality_work/round10/elementary/elem.py` |
| `7f81bfb6664f49e3a8019bb6df8c50380dfc871d` | `exclusions/32-middle-hall.md`, `33-two-hall.md`, `35-three-hall.md`, the matrix in `search/degree30/verify_two_hall.py` and the two matrices in `search/degree30/three_hall.json` |

I derived the elementary facts and a first set of expansion bounds from the conditions alone, as recorded in [blind.md](blind.md). The argument for strict expansion below follows the three Hall notes, with the two-row case shortened by the contraction argument. I checked the certificates independently, using formal projection equations and exact rational elimination. The two-square proof of the ordered-path estimate is independent of the path certificate.

## Setting and the event bound

For the graph formulation in `RESULTS.md`, the orthonormal-representation formula for $\vartheta(\overline H)$ maximizes $\sum_i|g_i^*\psi|^2$ over unit vectors with orthogonality at nonedges of $H$ and a unit state. The maximum is attained since the Gram matrix has finite order, unit diagonal and a compact feasible set. Each color contributes at most one by Bessel. Value three thus places $\psi$ in every color span, even if some allowed overlaps vanish.

Take such a unit state $\psi$ and the three orthonormal families. Delete zero-probability events and choose phases so $g_i^*\psi=\sqrt{p_i}$. Then $f_i=\sqrt{p_i}g_i$ satisfies $\sum_{i\in X} f_i=\psi$ in each context $X$. All nonzero overlaps between contexts must be edges. Work in any triangle-free tripartite extension of this graph, with maximality required only where specified. After deletion, use the spans of the retained vectors for the projections. In the complex case take real parts only after projection.

Write $P,Q,R$ for the projections onto $A,B,C$ and put
$$
D=2(P+Q+R)-3I-3\psi\psi^* .
$$
For $i\in A$, the neighbors in $B$ and $C$ are mutually orthogonal across the two sets. Thus $Qg_i\perp Rg_i$. Expanding the norm gives
$$
D\psi=0,\qquad Dg_i=2(Q+R)g_i-g_i-3\sqrt{p_i}\psi,\qquad
\|Dg_i\|^2=1-9p_i .
$$
This proves B1 and forces at least nine positive events per context.

For B5, write $\psi$ as the sum of its components in the two neighbor sets and their joint orthogonal complement. These three orthogonal vectors have squared norms $x,y,1-x-y$ and inner products with $g_i$ equal to $\sqrt{p_i},\sqrt{p_i},-\sqrt{p_i}$. Each norm is positive. Bessel gives
$$
p_i^{-1}\ge x^{-1}+y^{-1}+(1-x-y)^{-1}.
$$
With ten events and $a$ neighbors, the cap and its sum over the complement give $(a-1)/9\le x\le a/9$. The same holds for $y$.

**Why all thirty events must be positive.** If $A$ has nine positive events then all $p_i=1/9$ there, and $D$ vanishes on their span. On the subspace perpendicular to $\psi$ in that span, $2Q-I=-2R$ when applied to any vector. Since $2Q-I$ is an isometry, $R$ halves norms there. The same holds for $Q$. Polarization and $Q\psi=\psi$ give
$$
g_i^*Qg_j=\tfrac14\delta_{ij}+\tfrac1{12} .
$$
Every distinct pair in $A$ therefore has a common neighbor in $B$. For an edge $i b$, triangle freedom gives $g_b^*Rg_i=0$. Taking $g_b^*Dg_i=0$ yields $g_b^*g_i=\sqrt{p_b}$. Since $\sum_{i\in A}g_i=3\psi$, each $b$ has exactly three neighbors in $A$. Each covers three of the 36 pairs, so $B$ has at least 12 events, and likewise $C$. Thus every realization has at least 30 positive events. This is the lower bound used in A. Existence at 30 is not assumed.

## Paths, leaves and completion

**Contraction (B2).** If $i,j$ in the same context have no three-step path through the other two contexts in either order, replace them by $(f_i+f_j)/\sqrt{p_i+p_j}$. This preserves orthonormality and the state expansion. A new triangle would have required one of the missing paths. The resulting 29 events contradict the lower bound. Identical neighborhoods in even one other context forbid both path orders by triangle freedom, hence they are impossible.

**Distance (B3).** If $J$ is a set in one context at distance at least three from $i$, every $g_j^*(P+Q+R)g_i$ vanishes for $j\in J$, by absence of edges and two-step paths. Write $w=\sum_{j\in J}f_j$ and $m=\|w\|^2$. Then
$$
|(w-m\psi)^*Dg_i|^2=9p_i m^2\le m(1-m)(1-9p_i).
$$
Thus $9p_i+m\le1$, including $m=0$. This proof also covers distances measured before maximal completion.

**One missing path order (B3).** For distinct $i,j\in A$ put $x=f_i$, $y=f_j$, $p=p_i+p_j$, $t=\operatorname{Re}((Qx)^*Ry)$. Define triples
$$
u=(x,(2Q-I)x,(2R-I)x),\qquad
v=(y,(2R-I)y,(2Q-I)y).
$$
In each triple the squared norms all equal its event probability and the three pairwise real inner products sum to the negative of that probability. Indeed the vector sum is $2(Q+R)x-x$ or $2(Q+R)y-y$, with the same norm as the first entry. Only the symmetric part of the real cross Gram matrix $C_{kl}=\operatorname{Re}(u_k^* v_l)$ contributes to the quadratic forms below. With $d=\operatorname{Re}(x^*(Q+R)y)$, the symmetric part is
$$
\begin{pmatrix}0&d&d\\ d&4t-2d&0\\ d&0&e\end{pmatrix}
$$
by self-adjointness, isometry and $x^*y=0$. In particular $C_{12}=2\operatorname{Re}(x^*Ry)$ and $C_{21}=2\operatorname{Re}(x^*Qy)$ need not be identified. Put $b=(847,1017,765)$ and $a=(539,369,765)$. Multiplication now gives
$$
2629^2p^2\le \|b\cdot(u+v)\|^2+\|a\cdot(u-v)\|^2
=1228250p+7185024t.
$$
The inequality projects the first vector onto the state. For the identity, the off-diagonal entries of $bb^T+aa^T$ are all $1060290$, and $bb^T-aa^T$ cancels both free entries $d,e$ in the symmetrized cross term.

A missing $i$–$B$–$C$–$j$ path gives $t=0$, so $p\le 1228250/6911641<8/45$. In fact, dividing the right side by $2629^2$ to write $p^2\le \alpha p+\beta t$ gives
$$
p-6t\le \frac{(6\alpha+\beta)^2}{24\beta}
=\frac{1471070617129}{8276717744064}<\frac8{45}.
$$
This also proves the full inequality in Proposition 3.92(b).

**A single neighbor (B4).** Suppose $x\in A$ has unique $B$-neighbor $y$. Then $g_x^*g_y=\sqrt{p_x/p_y}$ and $g_x^*Rg_y=0$. Consequently
$$
g_x^*Dg_y=(1-3p_y)\sqrt{p_x/p_y}.
$$
Project $g_x$ off $\psi$ and apply Cauchy–Schwarz. This gives
$$
p_x\le \phi(p_y),\qquad \phi(z)=\frac{z(1-9z)}{1-5z},\qquad
\phi''(z)=\frac{-8}{(1-5z)^3}.
$$
The maximum is $1/25$ at $z=1/15$, and the tangents at $1/9$ and $4/45$ give $4p_x+9p_y\le1$ and $625p_x+495p_y\le64$. Two such events in one ten-event context, even with leaves into different contexts, would give total mass at most $2/25+8/9<1$.

**Maximality (B7).** Complete only among cross-context pairs. A missing pair must have a common neighbor in the third context, since otherwise one could add the edge. For $x\in A$ this gives
$$
N_C(x)=C\setminus\bigcup_{y\in N_B(x)}N_C(y).
$$
In particular a leaf $x$ with neighbor $y$ satisfies $|N_C(x)|=10-|N_C(y)|$. The identity remains valid when an added edge has zero overlap. All previous arguments used only orthogonality at missing edges and the absence of triangles.

## Strict expansion (B6)

If a set of $m$ rows has at most $m$ neighbors, pad those neighbors to $m$ columns. In a ten-by-ten pair the complementary $10-m$ columns then have at most $10-m$ neighbors. It suffices to exclude $m=2,3,4,5$. Size one is immediate from the state sum and size nine follows from size eight. The proof can be run on the original support, since adding edges only increases neighborhoods.

For this section alone use $[v,w]=9\operatorname{Re}(v^*w)$, $|v|^2=[v,v]$, and $q_i=9p_i\le1$. In particular $|\psi|^2=9$. Use rows of $C$, columns of $B$ and the remaining projection $P$ onto $A$. Write $X,Y$ for the sums of the confined rows and the covering columns, respectively. Put $d=|X|^2$, $u=|Y|^2$ and $c=[PX,PY]$. Confinement gives $[X,Y]=d$, so $d\le u$.

### A bound using the integer row degrees

For any row or column $i$, write $T_i$ for its vector $f_i$ projected onto the opposite context and $V_i=2(Pf_i+T_i)-f_i$. Then $|V_i|^2=q_i$ and $[V_i,\psi]=3q_i$. For a column $i$ adjacent to a row $j$, $[V_i,f_j]=[f_i,f_j]$. Summing over the covering columns gives $\sum_i[V_i,X]=d+2c$. Also
$$
4c=|P(X+Y)|^2-|P(X-Y)|^2\ge(d+u)^2/9-(u-d).
$$
Set $Z_i=V_i-(X+a\psi)/m$. For a confined row $j$ of degree $k_j$, summing $[Z_i,f_j]$ over its neighboring columns gives $(1-(1+a)k_j/m)q_j$. Bessel on the adjacent rows for each column, followed by Cauchy–Schwarz on the $k_j$ entries of each row, gives
$$
\sum_j q_j \frac{(m-(1+a)k_j)^2}{m k_j}
\le m\sum_i|Z_i|^2
=9a^2+(2a-1)d+(m-6a)u-4c
\le 9a^2+(2a-2)d+(m+1-6a)u-(d+u)^2/9. \tag{1}
$$
For complementary applications replace $(m,d,u)$ by $(10-m,9-u,9-d)$.

* For five rows take $a=1$. The minimum integer penalty is $1/15$, so $(d+u)^2/9\le 9-d/15<9$. The complementary application gives the opposite strict inequality.
* For four and six rows put $s=d+u$ and replace $-s^2/9$ by $(b^2-2bs)/9$. The choices $(a,b)=(3/4,27/4)$ and $(4/3,45/4)$ have minimum penalties $1/32$ and $1/18$. Twice the four-row bound plus the complementary six-row bound gives $0\le29/16-9d/16-u/9\le -5/24$, since $d,u\ge3$.

### Two rows

Twins and two leaves have already been excluded. Thus two confined rows $x,y$ and their covering columns $b,e$ must have exactly the three edges $xe,yb,ye$. Here the letters denote the weighted vectors themselves. Put $W=3\psi-2(P+Q)X+X$, the sum of the eight outside row vectors $V_i$, and $J=(11\psi-2Y)/4$. Expanding gives
$$
0\le 16\left(8\sum_{i\text{ outside}}|V_i-J/8|^2\right)
=120d+8u-32c-135=:L.
$$
Indeed $[W,Y]=3u-d-2c$ and $[W,\psi]=3(9-d)$. For the real Gram matrix $G$ of
$$
\psi,x,y,b,e,Pb,Pe,Rb,Re
$$
the order-nine integer matrix $M$ in note 33 satisfies $\operatorname{tr}(MG)=-31L$. Its nine leading minors are positive and its determinant is $1647406022208$. Thus $\operatorname{tr}(MG)>0$ because $G\succeq0$ and $[\psi,\psi]=9$. This contradicts $L\ge0$.

### Three rows

By the two-row result, any two confined rows cover all three columns. Their one-color neighborhoods are distinct by B2. The only possible sorted degree triples are $(1,2,3)$, $(2,2,3)$, $(2,2,2)$.

Apply (1) to the complementary seven rows with $a=3/2$. The minimum penalty is $1/84$. The tangent at $27/2$ and $9-u\ge6$ give
$$
0\le4d+2u-27/2-(9-u)/84,\qquad 2d+u\ge95/14.
$$
Since $d\le u$, this implies $d+u\ge9/2$. In (1) with $m=3,a=3/4$, the three penalties are $25/48,1/24,9/16$ while their weighted sum is at most $81/16-(d+u)/2-(d+u)^2/9\le9/16$. For $(1,2,3)$, total mass $d\ge2$ and individual masses at most one force the sum strictly above $25/48+1/24=9/16$, since the most expensive row has positive mass.

For $(2,2,3)$ write $x$ for the full row and $r=|x|^2$. By B5 a degree-two row has $q_i\le14/15$, since its neighbor mass $w\le2$ gives $1/q_i\ge 1/w+4/(9-w)\ge15/14$. Hence $r\ge d-28/15$. We have $[Px,PY]=0$ and $[x,X-Y]=0$. Using $X+x/2$ in the polarization bound and $s^2/9\ge s-9/4$ gives $4c\ge2d+r/4-9/4$. For $Z_i=V_i-(2\psi/3+5X/6)/3$ on the three columns, $\sum_i[Z_i,x]=-r/2$, so
$$
r/4\le 3\sum_i|Z_i|^2=4+5d/36-u-10c/3 .
$$
Consequently
$$
0\le47/8-55d/36-u-11r/24
\le47/8+77/90-95/14+3/72=-17/1260 .
$$

The remaining incidence is a six-cycle. For any $m$ rows with sum $U$, Cauchy–Schwarz bounds the squared norm of $2(P+Q)U-U$ by $m|U|^2$. Expanding gives
$$
8[PU,QU]\le(m-1)|U|^2. \tag{2}
$$
If no other row meets the three columns then $d=u$, so $X=Y$. Taking $U=X$ gives $8d^2/9\le2d$, contradicting $3d\ge95/14$. Thus a fourth row meets these columns.

Label the three rows $0,1,2$ and the three columns $3,4,5$, so row $i$ misses $i+3$. By relabeling matched pairs, the fourth row $6$ meets either only $3$, or at least $3,4$. The latter case places no condition at cell $(6,5)$. Put $U=\psi-\sum_{i\in\{0,1,2,6\}} f_i$ and take $G$ on $\psi$ followed by $(f_i,Pf_i,T_i)$ for $0\le i\le6$. In the two cases the matrices from note 35 give
$$
\operatorname{tr}(MG)+\sum_{i=0}^2 b_i[f_i,\psi-Y]
=K\big(8[PU,QU]-5|U|^2\big).
$$
The three corrections vanish by confinement. Each $M$ is positive definite, so the right side is positive, contradicting (2) on the six outside rows.

| Contacts of row 6 | $K$ | $b$ | $\det M$ |
|---|---:|---|---:|
| Only 3 | 314 | $(-3480,-3322,-3322)$ | 153917574921773255487664718491801024 |
| At least 3 and 4 | 58 | $(-596,-596,-612)$ | 21684496765272350977178653410891 |

This completes B6. In particular it uses neither the spectral input B8 nor a rigidity exclusion from a dimension-specific result. Each event's two neighbor sets form a zero rectangle. Ordinary Hall expansion in the two opposite contexts therefore bounds the sum of their sizes by ten. Both sizes are positive. If both were one, B7 would give the unique neighbor in one context degree nine into the third, leaving room for only the original event in the first. Such reciprocal leaves contradict the strict inequality $p_x<p_y$ in B4 applied both ways.

## Exact checks and attempts to falsify the assumptions

Run the following command from this directory, supplying the path to a clone containing both revisions.

```sh
python3 -S audit_inputs.py /path/to/threecontext
```

The checker reads data with `git show` and imports no repository code. It builds free real symmetric Gram entries, imposes $[Pu,v-Pv]=0$ for every known pair of images of each projection, then adds within-context orthogonality, state sums, missing-edge overlaps and the zero projected overlaps forced by triangle freedom. Rational row reduction leaves zero residual in each displayed certificate identity. The checker verifies each factorization $M=LDL^T$ by multiplication, with 60 positive pivots altogether across the original path certificate and the three Hall certificates.

* **Contacts matter.** If the edge $ye$ is dropped from the two-row check, the trace identity leaves $9088[Py,Pe]$. Dropping the last required contact of row 6 in each three-row case leaves $2466[Pf_3,Pf_6]$ or $596[Pf_4,Pf_6]$. These tests detect an accidental use of the wrong edge pattern.
* **Size matters.** The checker builds the affine-plane realization H33 from its integer weighted Gram matrix and verifies positive semidefiniteness, rank 20, state sums and triangle freedom. Three parallel lines in one 12-event context have exactly three neighbors in the other 12-event context. Splitting one point into two positive orthogonal events gives a rank-21 example with sizes $(10,12,12)$ and twins in the ten-event context. Thus neither strict expansion nor the contraction argument may be transferred to unrestricted context sizes.
* **The degree table needs a continuous bound.** The original `elem.py caps` helper samples a grid and bypasses the inequality test when the smaller degree is one. For a proof, minimize $1/x+1/y+1/z$ with $x+y+z=1$, the two degree intervals and positive entries. At the minimum, all coordinates not fixed at endpoints coincide, by strict convexity. Enumerating lower, upper and free for each of $x,y$ therefore suffices. Exact enumeration with the leaf cap recovers all 25 unordered pairs with positive degrees and sum at most ten, even checking $(1,1)$ before its exclusion. For $(1,9)$ the maximizing triple is $(1/18,8/9,1/18)$ and $10p_i\le80/297$.

No failing instance was found under the stated hypotheses. The controls above deliberately remove a condition or change a context size. This audit covers the local inputs only. The averaged model, spectral bounds and final infeasibility certificates require separate checks.

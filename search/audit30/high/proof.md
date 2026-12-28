# The higher moments for three contexts of ten events

The following derivation covers the rows from `curvature.py`, `adjacent_mass.py`, `edge_commutator.py`, `rootwords.py`, `incidence.py`, `incidence_projection.py`, `pair_charge.py` and the local rows of `pencil.py`. It uses the two-root and edge moments of the earlier modules. No dimension assumption is needed. The spectral input here is \(F\le 41I/20\) on \(\psi^\perp\). The only other numerical input is the degree bound \(b_d t_i\le a_d\), where \(t_i=10p_i\). The analysis concerns the model with `dim=False`.

## Conventions and scales

Use the same letters \(A,B,C\) for the contexts and their orthogonal projections. Write \(J=\psi\psi^*\), \(F=A+B+C\) and

\[
S=2F-3I-3J,\qquad T=S^2=(2F-3I)^2-9J,\qquad T_0=T+9J.
\]

Thus \(S\psi=T\psi=0\). Choose event phases with \(\langle g_i,\psi\rangle=\sqrt{p_i}\) and put \(f_i=\sqrt{p_i}g_i\). Each context sums to \(\psi\) in the \(f\) coordinates. Use \((u,v)=\operatorname{Re}\langle u,v\rangle\) for Gram entries. This is the inner product in the realification, also for scalar columns with complex values. Squared norms always include the imaginary part.

Let \([x]_d\) denote the average over the six orders of the contexts and the ten choices \(i\in A\), multiplied **inside** the average by the indicator of the ordered degree pair \(d=(d_B,d_C)\). Write \([x]=\sum_d[x]_d\), \(\{x\}_d=10[x]_d\) and \(\{x\}=10[x]\). The braces thus sum over roots and average over orders. A pair profile average additionally samples a uniform partner, from the nine other events in \(A\) or all ten in \(B\), with the profile indicator inside the average. Denote this average by \(\mathbb E_\pi\). To sum over partners multiply by nine or ten. In particular \(\{\sum_{j\in B}x_{ij}\}=100\mathbb E_{i,j}x_{ij}\). These measures never divide by a profile frequency, so zero-frequency profiles are harmless.

At root \(i\) abbreviate

\[
\begin{gathered}
g=g_i,\quad p=p_i,\quad t=10p,\quad u=Bg,\quad v=Cg,\quad z=Cu,\quad w=Bv,\\
U=(I-A)u,\quad V=(I-A)v,\quad h_0=g-u-v,\\
q=\|u\|^2,\quad K=\|Au\|^2,\quad L=(Au,Av),\quad
\eta=\|z\|^2,\quad \xi=(z,w),\quad
\beta=(Au,z),\quad \gamma=(Au,w).
\end{gathered}
\]

A prime interchanges \(B,C\), thus \(q'=\|v\|^2\), \(\beta'=(Av,w)\) and \([x']_d=[x]_{d^{\rm rev}}\) for the corresponding statistics. Let \(R_B,R_C\) project onto the completed neighborhoods of \(i\). Write \(n=R_B\psi,\ m=R_C\psi,\ M=10\|n\|^2,\ M'=10\|m\|^2\). Triangle freedom gives \(R_B R_C=0,\ R_Bu=u,\ R_Cv=v,\ R_Bw=R_Cz=0\). In particular \(u,v,h_0\) are mutually orthogonal and their state components are \(\sqrt p,\sqrt p,-\sqrt p\).

The following dictionary specifies the root statistics used throughout. Entries in the right column are averaged with \([\,\cdot\,]_d\).

| Stored expression or table | Integrand |
|---|---|
| `r, t, 2 half_second` | \(1,t,t^2\) |
| `q, w` in `curvature.tables` | \(q,tq\) |
| `K, U, k, B` in the same tables | \(K,L,(Tg,Au)-(1-9p)q,\|ATg\|^2-(1-9p)^2\) |
| `diag, diag_mix, C, X` | \(q^2,qq',\eta,\xi\) |
| `comm_uz, comm_uw` | \(\beta,\gamma\) |
| `m, y, 64 mass2, 64 mass_mix` | \(M,tM,M^2,MM'\) |
| `8 qm(d,1), 8 qm(d,0)` | \(qM,qM'\) |

The two off-diagonal entries in the `k, B` row are sums over \(j\ne i\) in \(A\). Expanding \(A=\sum_{j\in A}g_jg_j^*\) gives exactly the factors nine in `curvature.tables`. For \(K,L\) the diagonal terms are \(q^2,qq'\). The sums that define \(q,tq,M,tM\) run over ten partners in \(B\). The profile names sort the two degrees, together with the common-neighbor counts. Exchanging endpoints conjugates the scalar coefficients. Exchanging the two unused contexts also swaps the common counts, both degrees' coordinates and the two intermediate projection names. The checker verifies that these labels distinguish all 4,924 underlying profile orbits before further filtering.

## Same-context curvature and the ordered path

Compression and \(A^2=A\) give

\[
ATA=A-9J+4A(BC+CB)A,\qquad
BTA=-3BA-9J+4B(AB+AC+CB)A .
\]

Thus \(\delta_i=(g_i,Tg_i)=1-9p_i\), since a diagonal \(BC\) path would give a triangle. Consequently \(\operatorname{tr}(ATA)=10-9=1\), \(ATA\le A-J\), and \(T_0\) has unit diagonal on every context. For any event subset in one context, compression of \(T\) is bounded by the sum of its \(\delta_j\) times the identity on that subset. This uses positivity and the trace. The same rule holds for \(T_0\) with the subset cardinality. A union of two orthogonal neighborhoods also has an orthonormal event basis.

Set \(s_{ji}=\langle g_j,Tg_i\rangle,\ r_j=\sqrt{p_i p_j}\). For distinct events in \(A\) one has

\[
100 r_j\operatorname{Re}s_{ji}
 =400\big((Bf_i,Cf_j)+(Cf_i,Bf_j)\big)-900p_i p_j.
\]

Averaging gives `A` at `curvature.py` line 45. Line 46 is \(100\mathbb E_\pi(\delta_i\delta_j-|s_{ji}|^2)\ge0\), by Cauchy applied to \(Sg_i,Sg_j\). Line 47 is 100 times the averaged Gram of \(\sqrt{p_i}Sg_j,\sqrt{p_j}Sg_i\). Line 62 is ten times the averaged Gram of the scalar columns

\[
10r_j,\quad \langle g_j,Bg_i\rangle,\quad
\langle g_j,Cg_i\rangle,\quad s_{ji}.
\]

A middle column is absent when there is no corresponding common neighbor.

**Ordered paths, line 49.** Here is an independent rational sum of squares. Put \(D_0=p_i+p_j\), \(h=(Bf_i,Cf_j)\) and

\[
Y_i=(Bf_i,Cf_i,Bf_i+Cf_i-f_i),\quad
Y'_j=(Cf_j,Bf_j,Cf_j+Bf_j-f_j),\qquad X_\pm=Y_i\pm Y'_j.
\]

Within each triple the vectors are orthogonal. Their squared norms sum to the corresponding \(p\). Their cross Gram is

\[
\begin{pmatrix}h&x&h\\ y&k&k\\ h&k&h+k-x-y\end{pmatrix},
\quad
x=(Bf_i,Bf_j),\quad y=(Cf_i,Cf_j),\quad k=(Cf_i,Bf_j).
\]

In particular the bottom-right entry uses \(f_i\perp f_j\). Let

\[
P=\begin{pmatrix}728&387&621\\387&206&330\\621&330&530\end{pmatrix},\qquad
Q_0=\begin{pmatrix}8&63&39\\63&530&330\\39&330&206\end{pmatrix}.
\]

The leading principal minors are \((728,199,44)\) and \((8,271,116)\), so both matrices are positive definite. With a dot denoting entrywise contraction and \(G\) a Gram matrix, expansion gives

\[
P\cdot G((I-J)X_+)+Q_0\cdot G(X_-)
   =736\left(D_0+6h-\frac{45}{8}D_0^2\right).
\]

Indeed the three diagonal sums of \(P+Q_0\) are 736, each state component of \(X_+\) is \(D_0\), and the sum of entries of \(P\) is 4140. Vanishing would force \(X_-=0\) and all columns of \(X_+\) parallel to the state. This contradicts orthogonality within \(Y_i\), whose three state components all equal \(p_i>0\). Divide by 736 and add \((45/8)(D_0-8/45)^2\) to obtain

\[
8/45-D_0+6h>0.
\]

Line 49 takes 90 times the average and includes both orders. If one order has no path then its \(h=0\), proving the strict bound used in the elementary analysis.

## Traces and the local pencil

Use the ordered trace sums \(Q=\sum_{X\ne Y}\operatorname{tr}XY\), \(D_*=\sum_{X\ne Y}\operatorname{tr}XYXY\). With \(Y,Z\) the two other contexts in either order set

\[
C_*= \sum_X\operatorname{Re}\operatorname{tr}XYXZ,\qquad
X_5=\sum_X\operatorname{Re}\operatorname{tr}XYZYZ .
\]

The stored global quantities after multiplying their variables by 32 are \(D=D_*-Q/2+3/8,\ C_{\rm glob}=2C_*,\ Q,\ X_5\). In particular \(C_{\rm glob}=60[\eta]\), \(X_5=30[\xi]\) by summing the root basis and allowing cyclic rotation and reversal. These are `pencil.py` line 102. For `curvature.py` line 69, evaluate \(\sum_{A,B,C}\operatorname{Re}\operatorname{tr}(ATA B)\) over the six orders. Using the compressed formula gives \(Q-54+16X_5\). The diagonal terms give \(Q-54[tq]\), the others \(60[(Tg,Au)-\delta_i q]\). Subtracting gives the row.

In \(\operatorname{tr}F(2F-3I)^4\), compress adjacent equal letters cyclically and identify rotations, reversals and context renamings. The resulting coefficients for \(A,AB,ABAB,ABAC,ABABC\) are \(3,96,-96,-192,480\), respectively. The three-letter trace vanishes by triangle freedom. Each class contributes its coefficient times the mean of the representative trace over orders. Subtract \(3\cdot3^4=243\) for the state. Therefore

\[
\operatorname{tr}(FT^2)=-213+16Q-16D_*-64C_*+160X_5
 =160X_5-16(D+2C_{\rm glob})+8Q-207.
\]

The variable `Y` in `curvature.py` is \(100[\|ATg\|^2]\), so \(3Y=10\sum_X\|XTX\|_{\rm HS}^2\). Line 71 is exactly \(10\sum_X\|(I-X)TX\|_{\rm HS}^2\ge0\).

For `pencil.py` lines 90 and 91 use

\[
\mathcal P=(u,v,h_0,z,w,10\sqrt p\,\psi).
\]

The weights on \(G(\mathcal P)\) are \(a_d-b_dt\) and \(t\), respectively, inside \([\,\cdot\,]_d\). For example \((u,z)=\eta,\ (v,w)=\eta',\ (h_0,z)=-\eta\). The weighted entries for \(z,w\) are the corresponding twice-projected moments. Line 94 is \(b_d\) times the averaged Gram of

\[
z,\quad tz,\quad 10\sqrt p\,(\psi-m)
\]

with the nonnegative addition \([(a_d-b_dt)t\eta]_d\) on the middle diagonal. Indeed \(z\perp m\) and the last squared norm is \(10t-tM'\). The swapped order gives the \(w\) version. The global pencil matrices are outside the checked model.

## Neighborhood probabilities

The diagonal and off-diagonal expansion of \(M^2\) gives the first `adjacent_mass.py` equation. A repeated event contributes \([d_Bt^2]\) by reversing the edge. For distinct events in one context count each ordered pair once per common neighbor in the designated other context, hence the factor nine. Expanding \(MM'\) gives the second equation. Endpoints in different contexts with a common neighbor are nonadjacent, and the factor is ten.

The six columns at line 61 are the scalars \(1,t,M,M',q,q'\). The three slacks at line 62 are

\[
Mq-t,\qquad M'q'-t,\qquad (10-M-M')(1-q-q')-t .
\]

They are Cauchy inequalities between \(u,v,h_0\) and \(n,m,\psi-n-m\), respectively, with a factor ten. Put \(D_B=10d_B-9M\), \(D_C=10d_C-9M'\). The defect sum over any subset is in \([0,1]\), so \(D_B,D_C\in[0,10]\). Lines 72, 76 and 78 average the following products, using the indicated exchanged versions where present.

* \(D_B(10-D_B)\).
* Each of \(D_B,10-D_B\) times each of \(q,q',1-q-q'\).
* \(D_BD_C,(10-D_B)D_C\).


## Root words

The initial blind list described this part in terms of \(f_i\). The unweighted rows use the **unit** event \(g\) for the word moments \([(g,Wg)]_d\). Reducing identical adjacent projections, dropping outer \(A\)'s, conjugating a word, or simultaneously exchanging \(B,C\) and reversing \(d\) preserves the keyed real moments. The known entries for the words
\(I,B,C,BC,BAB,CAC,BAC,BCB,CBC,BCBC\)
are the averages of
\(1,q,q',0,K,K',L,\eta,\eta',\xi\).
All word vectors \(Wg\) have state overlap \(\sqrt p\).

At `rootwords.py` line 136 the model appends the following matrices. For a positive operator \(D\), the notation “under \(D\)” means the Gram of \(D^{1/2}\) applied to each indicated vector. Every matrix is averaged with \([\,\cdot\,]_d\).

1. All 15 reduced words of length at most three acting on \(g\), under \(10(I-J)\).
2. The seven words of length at most two under \(10(41I-20F+19J)\). This operator vanishes on \(\psi\), and positivity off the state is precisely the stated spectral input.
3. For each of \(X=A,B,C\), use the corresponding list \((g,Au,Av)\), \((u,w)\), \((v,z)\) under \(10(X-J-XTX)\). The entries equal ten times the ordinary inner product minus ten times its \(T_0\) version plus \(8t\).
4. The list \((u,v)\) under the compression of \((d_B+d_C)I-T_0\) to \(R_B+R_C\). The trace bound applies by orthogonality of the neighborhoods.

The scalar rows follow from the same trace bound. For \(u\) use the \(d_B\)-dimensional range of \(R_B\), giving
\(d_B q-(u,T_0u)\ge0\), with equality if \(d_B=1\) (lines 161 and 163). For \(w\) the complementary range \(B-R_B\) gives \((10-d_B)\|w\|^2-(w,T_0w)\ge0\) (164). For \(T\) on \(R_B\), line 167 is

\[
10\big((d_B-9M/10)q-(u,Tu)\big)\ge0 .
\]

The same reasoning applies to \(v,z\) after swapping.

For line 169, \((g,T_0Au)=(g,TAu)+9p\), where the diagonal term of \((g,TAu)\) is \(\delta_i q\). Line 176 uses

\[
(g,T_0(g+4ABCg+4ACBg))=\|AT_0g\|^2=\|ATg\|^2+81p .
\]

Here \(AT_0g=g+4ABCg+4ACBg\). The right side expands as in the trace calculation. Summing the real moment of a reduced word over \(d\) yields \(1/10\) times the order-averaged real trace of \(AW\). This proves all identifications at line 195.

For line 219 write \(A_-=A-g g^*\). Use the four vectors \(A_-u,A_-v,A_-z,A_-w\), then the vectors
\(10\sqrt p\sum_{j\in H} f_j\)
for the disjoint partner groups \(H\subset A\setminus\{i\}\). The groups distinguish the two common counts truncated at two and the two flags for absence of first-root-only neighbors. The squared norm of each appended column is \(\sum_{j\in H}t_i t_j\). The four leading columns require subtracting only \(q^2,qq',(q')^2\) for the removed root direction. Summing over the other events gives the factors nine. The link identities at lines 224–238 are verified next.

## Commutator columns and endpoint reversal

For \(j\in B\) abbreviate \(x_j=\langle g_j,x\rangle\) for any column \(x\) and put \(y_j=g_j^*g\). With \(r_j=\sqrt{p_i p_j}\), use the two lists of scalar columns

\[
\mathcal E_j=(y_j,r_j,U_j,V_j,z_j),\qquad
\mathcal N_j=(w_j,r_j,U_j,V_j,z_j).
\]

The first list is for neighbors, where \(w_j=0\). The second is for non-neighbors, where \(y_j=0\). Let \(G_d,N_d\) denote the averages of the respective Gram matrices, summing over \(j\) in the appropriate subset before applying \(\{\cdot\}_d\). Each edge-profile matrix at `edge_commutator.py` line 68 has scale \(100\mathbb E_\pi\). Thus its leading entries are \(100\mathbb E_\pi|y_j|^2,\ 100\mathbb E_\pi r_j\operatorname{Re}y_j,\ 100\mathbb E_\pi r_j^2\). The named `edge_comm` and `nonedge_comm` variables have an additional factor ten in their Gram matrices.

On exchanging \(i,A\) with \(j,B\) and conjugating, the first three columns are fixed. The last two become
\((w_j-z_j,w_j-V_j)\).
Indeed \(U_j=y_j-\langle g_j,ABg\rangle\) and \(V_j=w_j-\langle g_j,ACg\rangle\). This proves the signed interchange \((-z_j,-V_j)\) on edges, including when both endpoint degrees agree. On nonedges it proves lines 139–142 after summing all degrees. The first three columns have zero total real inner product with \(V_j+z_j-w_j\), and the sum of \(|V_j|^2-|w_j-z_j|^2\) vanishes.

The rooted identities at lines 82–85 use

\[
\begin{aligned}
(Tg,Au)-\delta_i q&=4(\beta+\gamma)-9p+9pq,\\
(u,U)&=q-K,\qquad (u,V)=-L,\qquad (u,z)=\eta .
\end{aligned}
\]

The first follows from \(ATA\) and the next three use \(u=R_Bu\). Also \([\beta]=[\gamma]=[\xi]\) by cyclically reducing the real traces of \(ABACB,ABABC,ABCBC\) and averaging context names. At `rootwords.py` lines 224–225 these \(\beta,\gamma\) are the root word moments of \(BACB,BABC\). At line 238, for \(x,y\in(U,V,z)\), the sum of the corresponding \(G_d,N_d\) entries is \(\{(x,By)\}_d\), by orthogonal resolution of \(B\).

The remaining `edge_commutator.py` matrices are all at scale \(\{\cdot\}_d\). They use the full vector lists below.

| Line | Vector list | Common projection |
|---|---|---|
| 107 | \(h_0,\sqrt p\,\psi,U,V,z,w\) | \(I-R_B-R_C\) |
| 120 | \(w,\sqrt p\,\psi,U,V,z\) | \(B-R_B\) |
| 134 | \(g,v,U,V,z\) | \(I-B\) |

For 107, \(h_0\) has zero component on both neighborhoods, \(w\) has zero component on the first and \(z\) on the second. The two subtracted edge matrices therefore use slots \((1,2,3,4)\) and \((1,3,2,5)\) with zero-based indexing. For 120, \(w\) is unchanged and the second column starts in \(B\). For 134 use \(Bg=u,\ Bv=w\), and subtract the two parts \(G_d+N_d\) on \(U,V,z\). For example \((v,(I-B)U)=\gamma-L\) and \((v,(I-B)V)=q'-K'-\eta'+\beta'\). The exact reconstruction expands each matrix from the ordinary Gram of \(g,u,v,z,w,\sqrt p\,\psi,Au,Av\).

## Pair charges

The compression \(BTA\) gives, with zero terms omitted on the corresponding subset,

\[
s_{ji}=y_j+4w_j-9r_j-4U_j-4V_j+4z_j .
\]

Thus the coefficient vector is \((1,-9,-4,-4,4)\) on \(\mathcal E_j\) and \((4,-9,-4,-4,4)\) on \(\mathcal N_j\). Lines 26–27 of `pair_charge.py` apply the same Cauchy slack and two-vector Gram as lines 46–47 of `curvature.py` to each edge profile. Line 58 of `incidence.py` sums \(\delta_i\delta_j-|s_{ji}|^2\) over non-neighbors with \(\{\cdot\}_d\), using \(\sum_{j\in B}\delta_j=1\) to subtract the edge terms.

For `pair_charge.py` line 50 let \(H=(h_0,u,v)\), \(\widetilde H=(I-J)H\), and let \(D\) be either the neighbor or non-neighbor subset in \(B\). The matrix is

\[
100\left[\sum_{j\in D}
\left(\delta_j G(\widetilde H)
 -G\big(\langle Sg_j,H_\ell\rangle:\ell=0,1,2\big)\right)\right]_d .
\]

Each difference is positive because \(Sg_j\perp\psi\) and \(\|Sg_j\|^2=\delta_j\). Equivalently the entries form the real Gram of the exterior products \(Sg_j\wedge\widetilde H_\ell\). The ordinary diagonal of \(H\) is \((1-q-q',q,q')\), with the rank-one subtraction from state components \(\sqrt p(-1,1,1)\). Also \(\sum_{j\in D}\delta_j\) equals \(d_B-9M/10\) or its complement to one. The scalar columns against \(Sg_j\) are

\[
-w_j+3r_j+2U_j+2V_j-2z_j,\quad
y_j-3r_j-2U_j+2z_j,\quad
3w_j-3r_j-2V_j.
\]

Their Gram is formed with ten times \(G_d\) or \(N_d\) to obtain the displayed normalization.


## Incidence sums

Write \(m_{ij}\) for the number of common \(C\)-neighbors of \(i\in A,j\in B\). It vanishes on edges. The seven auxiliary values returned by `incidence.py` have the following meanings. The subscript \(0\) on a letter here separates a scalar from a projection.

\[
\begin{gathered}
d_0=\{\|n\|^2\},\quad B_0=\{\|An\|^2\},\quad
C_0=\{\|Cn\|^2\},\quad a=\{(An,Am)\},\\
e=\{(Cn,Bm)\},\qquad
b=\left\{\sum_j m_{ij}r_j^2\right\}=\{\|n\|^2\|m\|^2\},\qquad
c=\left\{\sum_j m_{ij}^2 r_j^2\right\}.
\end{gathered}
\]

Here and below sums over \(j\) in the nonedge data may include all of \(B\) if their summands contain \(m_{ij}\). For \(d_0\) reverse the marked edge to obtain \([d_B t]\). Expanding \(B_0,C_0\) on two neighbors gives diagonal terms \([d_B tq],[d_B tq']\). Each off-diagonal ordered pair in the same context occurs once per common neighbor, giving the factor nine. Expanding \(a\) gives the sum of \(\operatorname{Re}\langle f_j,Cf_i\rangle\) with multiplicity \(m_{ij}\), after renaming contexts. This accounts for the factor ten on the two-root data. For \(e\) use the twice-projected Gram entry \((5,6)\).

Three changes of the marked root explain the extra column in lines 64 and 54 of the two incidence files. In all three, expand \(m_{ij}\) as a sum over \(k\in C\) adjacent to both endpoints, then take \(k\) as root. The scalar column \(m_{ij}r_j\) on nonedges has squared norm \(c\). Its inner products with \(w_j,r_j,U_j,z_j\) are respectively \(a,b,-e,\alpha\), where

\[
\alpha=\{(An,Bm)\}.
\]

For \(w_j\) the summand after removing \(m_{ij}\) is \((f_j,Cf_i)\). For \(U_j\) the nonedge gives \(-(f_j,AB f_i)=-(Af_j,Bf_i)\). For \(z_j\) it gives \((f_j,CB f_i)=(Cf_j,Bf_i)\). These are exactly the stated quantities after the change of root. Reversal of the nonedge gives inner product \(a-\alpha\) against \(V_j\). Hence `incidence.py` line 64 takes the Gram on \((w_j,r_j,U_j,V_j+z_j,m_{ij}r_j)\), summed with braces. The projected file takes 80 times the analogous six-column Gram with \(V_j,z_j\) separate.

At line 55 of `incidence.py`, \(G_d[1,4]=\{(n,CBf_i)\}_d=\{(Cn,CBf_i)\}_d\). This is the twice-projected entry named \((1,3)\). To read the remaining blocks put \(x=\{(n,\sqrt p\,U)\}, y=\{(n,\sqrt p\,V)\}\), the two cross entries accumulated from \(G_d\). For each sign \(\sigma\), line 72 is half the brace average of the Gram of

\[
(I-A)(n+\sigma m),\qquad 3\sqrt p\,(U+\sigma V)
\]

with the nonnegative addition \(\tfrac12\{(1-9p)\|U+\sigma V\|^2\}\) on the second diagonal. In particular \((n,m)=0\), so the diagonals are \(d_0-B_0-\sigma a\) and \(\{q-K-\sigma L\}\), and the cross term is \(3(x+\sigma y)\).

Line 79 is ten times the brace average of the Gram of

\[
(I-A)(n+m),\qquad f_i-p\psi,\qquad Sf_i .
\]

The first column is orthogonal to the second. Its entry against the third is \(40(x+y)\) after scaling. Since \(\{p\}=1\), the remaining off-diagonal is \(40[tq]-10-3[t^2]\) and the last two diagonals are \(10-[t^2]\) and \(10-9[t^2]\).

## Projected incidence

The nine vectors used at `incidence_projection.py` lines 57–104, in zero-based order, are

\[
X=(f_i,n,m,Bf_i,Cf_i,Cn,Bm,CBf_i,BCf_i).
\]

Denote \(\{G(X)\}_d\) by \(\mathcal T\), \(\{G(AX)\}_d\) by \(\mathcal A\), and \(10\{G(JX)\}_d\) by \(\mathcal P\). The state components are \(p,\|n\|^2,\|m\|^2,p,p,\|n\|^2,\|m\|^2,p,p\). Thus the possible entries of \(\mathcal P\) are precisely averages of \(t^2,tM,tM',M^2,(M')^2,MM'\). In particular \(10G_d[1,1]=[tM]_d\). Entries of \(\mathcal A\) involving \(f_i\) already equal the ordinary ones. On a pair such as \(n,Bf_i\), subtracting \(G_d[1,2]\) removes the orthogonal complement of \(A\). The \(Cf_i\) version uses \(G_d[1,3]\), and the \(m\) versions exchange contexts. Remaining entries are new named moments. Equal-degree symmetry acts by interchanging slots \(1,2\), \(3,4\), \(5,6\), \(7,8\) simultaneously.

At line 102 take \(AX\) and append the sums of \(f_j\) for the groups of other \(A\) events in the refined twice-projected matrix. These groups distinguish the two truncated common counts and the partner degree. They are in \(A\), so their cross terms with \(AX\) are unchanged, and distinct groups are orthogonal. The last singleton \(f_i\) of the original construction is dropped. Line 103 takes ten times the brace Gram of \((A-J)X\) and line 104 the brace Gram of \((I-A)X\) after deleting the zero \(f_i\) column.

For \(1\le i,k\le4\), \(SX_i=2AX_i+2X_{i+4}-X_i-3JX_i\). Hence \(\mathcal R_{ik}=10\{(SX_i,SX_k)\}_d\) expands to

\[
10\left(\mathcal T_{ik}+4\mathcal T_{i+4,k+4}
-2\mathcal T_{i+4,k}-2\mathcal T_{i,k+4}
+4\mathcal A_{i+4,k}+4\mathcal A_{i,k+4}\right)-9\mathcal P_{ik}.
\]

For the \(B\) side take \(Y=(n,Bf_i)\) and \(\Delta=d_B-9\|n\|^2\). The swapped order proves the \(C\) side.

* Line 124 takes \(10\{G((B-J-BTB)^{1/2}Y)\}_d\).
* Line 130 takes \(10b_d\{\Delta G(Y)-G(SY)\}_d\) plus the nonnegative addition \(10[(a_d-b_dt)\Delta q]_d\) on the second diagonal. The difference is positive by the trace bound on \(R_B\). For entries involving \(n\), \((n,Bf_i)=p\) and \(\|n\|^2=(n,\psi)\), explaining the \(-9\mathcal P\) terms.
* Line 131 takes \(100[(1-\Delta)\|\psi-n\|^2-\|S(\psi-n)\|^2]_d\ge0\), using the trace on \(B-R_B\). Here \(\|\psi-n\|^2=1-\|n\|^2\).
* At line 145 use \(Z=(g,u,v,z,w)\). The two matrices are \(10[(a_d-b_dt)G((A-J)Z)]_d\) and \([(a_d-b_dt)G((I-A)Z)]_d\), omitting the zero first column in the latter. The \(\sqrt p\)-weighted copies of these vectors occur in \(X\).

For line 48 sum over all degrees and context orders. The two identities are

\[
\{(Bf_i,ACn)\}=\{(n,ABCf_i)\},\qquad
\{(Bf_i,ABm)\}=\{(Bm,CBf_i)\}.
\]

In the first expand \(n\) and reverse the edge between \(A,B\). In the second expand \(m\) and reverse the edge between \(A,C\). For instance \((Bf_i,AB f_j)\) becomes \((Bf_j,CB f_i)\) in the second identity. The multiplier two for asymmetric degrees is implemented by including both orders, with their slots exchanged.

The first three equalities at line 49 identify the summed entries \(\mathcal A_{11},\mathcal A_{12},\mathcal T_{15}\) with \(B_0,a,C_0\). For the fourth expand \(10\{(n,Tn)\}\) on the two marked \(B\) events. On the diagonal this gives \(10d_0-9[d_B t^2]\). Off the diagonal each ordered pair contributes the `curvature.py` charge \(100r_j\operatorname{Re}s_{ji}\) in its profile average times nine and its common-neighbor count. This proves `HH = req`.

Finally \(\mathrm{HX}=10\{(n,Tm)\}\) uses the cross-context compression for \(T\). The term \(-3(n,m)\) vanishes. The three length-three terms give \(e,\alpha,\alpha\) by exchanging \(B,C\), and the state term gives \(-9b\). Thus \(\mathrm{HX}=40e+80\alpha-90b\). The code's variable named `alpha` is \(80\alpha\), the normalization needed at line 54.

## Independent reconstruction and limits

Run `python high/check_high.py` from the audit directory. The script uses the instrumented build only for the variable dictionary, two-root cell data, output rows and their provenance. It reconstructs the eight groups of rows without invoking their production row helpers. It checks every matrix slot, including both triangles, as an integer coefficient vector. It independently enumerates cyclic traces, tests the rational ordered-path certificate, solves the degree caps by exact active sets, and assembles the root and residual Grams by linear transformations. It also checks that no eligible row from these modules remains unmatched. The script prints the counts per module. Its scalar position count includes 8,101 scalar rows and 756,789 matrix entries.

Run `python high/operator_checks.py` for a separate, generator-free test of the operator identities. It reduces noncommuting words with idempotence and the common state, imposing the triangle zero only on the indicated diagonal and support zeros only at the directed pair under test. It checks the signs on reversing a pair before taking real parts. As negative controls, reversing one sign or changing the coefficient of \(z_j\) from four to three leaves a nonzero formal discrepancy in both support cases.

The full unfiltered generator gives 14,146 equations, inequalities and blocks in scope, comprising 764,890 scalar positions with 2,939,925 nonzero coefficients. The leaf and no-leaf generators differ by the final elementary row outside this scope. No discrepancy was found in the covered rows. The comparison assumes the primitive two-root cell interpretation and the named earlier moments. It does not certify the combinatorial reductions, the two spectral inputs of the overall model, the excluded global pencil matrices, or the final integer certificate.

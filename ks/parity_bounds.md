# Parity bounds for four covering bases

**Current bound.** The proof below excludes nine labels. The
[eleven-label certificate](parity11.md) extends the exclusion to eleven
in all dimensions using the same weighted identity. After toggling the
four covers, at least **thirteen** bases are needed. The earlier conditional
dimension bound below is retained for its structural constraints.

The [analytic omission bound](parity_omissions.md) gives a separate
proof and applies also at thirteen labels. In that case the only
multiplicities are one, three and five. At least [seven labels have
singleton classes](parity13_singletons.md), and the [minimum singleton
count](parity13_minimal.md) of $d/2$ requires dimension at least 18.

**Proposition (nine labels are impossible in every dimension).** Let four
pairwise disjoint orthonormal bases cover their union of $4d$ rays in
$\mathbb C^d$. An odd family of contained bases in which every ray occurs
an odd number of times must have at least **eleven** members. This applies
after toggling the four covers in a parity proof as in Proposition 5.22.
It makes no assertion about KS uncolourability without a parity proof.

*Proof.* Write $M$ for the odd number of bases, numbered $1,\ldots,M$.
With $m(r)$ the odd multiplicity of a ray and $P_r$ its projector,
subtracting the four cover resolutions from the $M$ label resolutions
and dividing by two gives
$$
\sum_r \frac{m(r)-1}{2}P_r=\frac{M-4}{2} I.
$$
The integer weights are nonnegative and at most $(M-4)/2$. Thus
$M\le5$ is impossible. For $M=7$, the positive-weight rays carry
three labels each, so no three can be pairwise nonorthogonal. In
general a positive-weight ray in no such triangle is impossible.
Indeed, taking a matrix element of the identity between this ray and a
nonorthogonal positive-weight neighbour forces their integer weights
to sum to a half-integer. If there is no such neighbour, its diagonal
matrix element already gives the contradiction.

Suppose $M=9$. The integer weights are at most two. A weight-two ray would have five
labels, so no triangle of pairwise nonorthogonal positive-weight rays
could contain it, as that requires at least $5+3+3$ distinct labels.
Hence only weights zero and one occur. Call the rays with one label
singletons and those with three labels triples.

For each three-element label set $A$, let $P_A$ project onto the span
of the rays whose label set is exactly $A$, using zero for an absent
class. These rays are orthogonal. Distinct classes sharing any label are
orthogonal too. Thus
$$
\sum_A P_A=\frac52 I,\qquad
T_j=\sum_{B\ni j}P_B,\qquad S_j=I-T_j,\qquad
\sum_{j=1}^9 S_j=\frac32 I.
$$
Here $T_j$ and $S_j$ are the triple and singleton projections in the
$j$th basis.

Fix a nonzero class $A$ and put $E=\operatorname{ran}P_A$. For each
unordered partition $p=\{B,C\}$ of the six labels outside $A$ into
triples, sandwich $\sum_D P_D=\tfrac52 I$ between $P_A$ and $P_B$.
Besides $A,B$, only $C$ can contribute. Hence
$$
P_A P_B=2P_A P_C P_B
$$
and likewise for all permutations of $A,B,C$. In particular
$P_A P_B P_A=P_A P_C P_A$, since both are $2P_A P_B P_C P_A$.
Define $Q_p=4P_A P_B P_A$ on $E$. Each $Q_p$ is an orthogonal
projection. Indeed,
$$
(P_A P_B P_A)^2
=P_A(P_B P_A P_B)P_A
=P_A P_B P_C P_B P_A
=\tfrac14 P_A P_B P_A.
$$
The last equality uses $P_A P_B P_C=\tfrac12 P_A P_C$ and
$P_A P_C P_B=\tfrac12 P_A P_B$. Summing over the pairs gives
$$
\frac12\sum_p Q_p
= P_A\left(\sum_{B\ne A}P_B\right)P_A\big|_E
=\frac32 I_E.
\tag{1}
$$

Choose a pair $p=\{B,C\}$ with $Q_p\ne0$ and a unit vector
$u\in\operatorname{ran}Q_p$. Put $\sigma_j=1$ on $B$, $\sigma_j=-1$
on $C$, and zero on $A$. The self-adjoint operator
$L=\sum_j\sigma_j S_j$ lies between $-\tfrac32 I$ and $\tfrac32 I$,
since the $S_j$ are positive and sum to $\tfrac32 I$.
On the other hand $\sum_j\sigma_j=0$, so
$$
Lu=-\sum_j\sigma_j T_j u
=-\sum_{q=\{D,F\}}\left(\sum_{j\in D}\sigma_j\right)(P_D-P_F)u.
$$
Again the pairs split the six labels outside $A$. The vectors for
distinct pairs are orthogonal, since any triple from one pair meets
both triples from the other. The projector identities above give
$$
\|(P_D-P_F)u\|^2
=\langle u,(P_D+P_F-P_DP_F-P_FP_D)u\rangle
=\frac14\langle u,Q_q u\rangle .
$$
The squared coefficient in the sum for $Lu$ is nine for $q=p$ and
one for every other pair, whose triples each meet $B$ in one or two
labels. Thus by (1)
$$
\|Lu\|^2=\frac14\left(8\langle u,Q_pu\rangle+
\sum_q\langle u,Q_qu\rangle\right)=\frac{11}{4}>\frac94.
$$
This contradicts the operator bound. ∎

**Scope.** The proof only needs the nine label bases, odd multiplicities,
and the identity $\sum_r P_r=4I$. Four disjoint covers supply that identity.
In particular the argument rules out every six-dimensional trine
pattern in §5.12 without classifying the rays in their trine planes.
The bound counts the labels *after* toggling the cover. For a parity
proof containing all four covers, this means at least eleven internal
bases and hence at least fifteen selected bases in total.

**Proposition (eleven labels require dimension at least twenty).** Let $V$
be the union of four pairwise disjoint orthonormal bases in $\mathbb C^d$.
If there are eleven bases in $V$ in which each ray of $V$ occurs an
odd number of times, then $d\ge20$. The count is after toggling the four
disjoint covers. Thus in dimensions six through eighteen a parity proof
requires at least thirteen labels after toggling.

*Proof.* Take inner products to be linear in the second argument.
Number the eleven bases by labels. For each ray $r$ let $m(r)$
be the number of labels containing it, and let $P_r$ be its rank-one
projector. Subtracting the four cover resolutions of the identity from
the eleven label resolutions gives
$$
 \sum_r \frac{m(r)-1}{2}P_r=\tfrac72 I.
$$
The integer weights are nonnegative and at most three. A ray of weight three would have seven labels,
so a triangle through it in the positive-weight support would require
$7+3+3>11$ labels. This is impossible. A matrix element
between that ray and a nonorthogonal positive-weight neighbour would
force the two weights to sum to $7/2$. In the absence of such a
neighbour the diagonal matrix element would give $3=7/2$.
Likewise two weight-two rays cannot be nonorthogonal, since no third
positive-weight ray could be nonorthogonal to both and their two weights
do not sum to $7/2$.

Write $P_B,Q_A,S_j$ for the projections onto the triple, quintuple and
singleton classes, respectively, indexed by label sets of sizes three,
five and one. Put $Q=\sum_A Q_A$ and $q=\operatorname{rank}Q$.
The quintuple rays are mutually orthogonal, so $Q$ is a projection.
The weighted identity and the sum of the four covers give
$$
\sum_B P_B+2Q=\frac72 I,\qquad S=\sum_j S_j=\frac12 I+Q.
\tag{4}
$$
In particular the singletons span the space. Counting them gives
$d/2+q\ge d$, so $q\ge d/2$. Also $d$ is even.

**Step 1. Six signs at a quintuple.** Fix a nonzero quintuple class $A$.
For any split $p=\{B,C\}$ of its six remaining labels into triples,
$$
Q_A P_B=2Q_A P_C P_B,\qquad Q_A P_C=2Q_A P_B P_C.
\tag{5}
$$
Indeed, sandwich (4) between $Q_A$ and $P_B$. Only $Q_A,P_B,P_C$
can contribute, and the coefficient left for $Q_A P_B$ is
$7/2-2-1=1/2$. Thus by taking adjoints and summing,
$$
X_p=Q_A P_B Q_A=Q_A P_C Q_A,\qquad \sum_p X_p=\frac34 Q_A.
$$
Call $p$ active when $X_p\ne0$. Given a unit $u$ in the range of $Q_A$,
write $b_p=P_Bu$, $c_p=P_Cu$, and $w_p=\langle u,X_pu\rangle$.
Then $\|b_p\|^2=\|c_p\|^2=w_p$ and
$\langle b_p,c_p\rangle=w_p/2$ by (5). The pairs for different
splits are mutually orthogonal.

Use the signs $\sigma_{jp}$ equal to $+1$ on $B$, $-1$ on $C$ and
zero on $A$, and set $L_p=\sum_j\sigma_{jp}S_j$. Since each label
basis has singleton, triple and quintuple projections summing to
$I$, and $Q_Fu=0$ for $F\ne A$, we obtain
$$
L_pu=-\frac12\sum_t\langle\sigma_p,\sigma_t\rangle
(b_t-c_t),\qquad
\frac94\ge \|L_pu\|^2=\frac34+8w_p .
\tag{6}
$$
Here the coefficient has modulus three for $t=p$ and one otherwise,
and $\|b_t-c_t\|^2=w_t$. The inequality uses $-\tfrac32 I\preceq-S\preceq L_p\preceq S
\preceq\tfrac32 I$. Thus $X_p\preceq(3/16)Q_A$, and at least four
splits are active. Also $Q\ne I$. Indeed, if $w_p>0$, only the
quintuple class $A$ can overlap both $b_p$ and $c_p$, whence
$$
\langle b_p,Qc_p\rangle=\|X_pu\|^2
\le\frac3{16}w_p<\langle b_p,c_p\rangle.
$$

Varying $u$, the Gram matrix of the two maps $P_B|_{\operatorname{ran}Q_A}$
and $P_C|_{\operatorname{ran}Q_A}$ side by side is
$\left(\begin{smallmatrix}1&1/2\\1/2&1\end{smallmatrix}\right)\otimes X_p$
on the two copies of that space. Their joint image has dimension
$2\operatorname{rank}X_p$. Taking traces and using orthogonality across
splits gives
$$
d\ge2\sum_p\operatorname{rank}X_p\ge8\operatorname{rank}Q_A.
$$
Suppose henceforth that $d\le18$. Thus each nonzero $Q_A$ has
rank one or two. Write $r_A=\operatorname{rank}Q_A$ and
$n_A=\sum_p\operatorname{rank}X_p$, so $4r_A\le n_A\le d/2$.

**Step 2. Saturation and singleton bounds.** Say that $A$ is saturated
if every $X_p$ equals $3/16$ times a projection on
$E=\operatorname{ran}Q_A$. This is equivalent to $n_A=4r_A$ by the trace
bound from Step 1. In particular every rank-one class with four
active splits is saturated.

For a saturated class we claim $S_j E\subseteq\operatorname{ran}Q$
for every $j$. Write $X_p=(3/16)\Pi_p$. Where $\Pi_p u=u$ for a unit
$u\in E$, equality in (6) gives $L_pu\in\operatorname{ran}Q$.
Indeed $u$ has spectral support for $L_p$ at $\pm3/2$ only, where
$-S\preceq L_p\preceq S$ forces $S$ to act by $3/2$.

Let $F:\bigoplus_p\operatorname{ran}\Pi_p\to\mathbb C^6\otimes E$
send the $p$th summand by $h\mapsto\sigma_p\otimes h$, omitting the
five zero coordinates of each sign vector. Let $Y$ map the same direct
sum to the physical space by $h\mapsto(P_B-P_C)h$ on that summand.
The map $(P_B-P_C)|_E$ vanishes on the kernel of $\Pi_p$. Thus by (6),
$YF^*F$ on the $p$th summand acts by $-2L_p$, so its image lies in
$\operatorname{ran}Q$. Since $\operatorname{ran}(F^*F)=
\operatorname{ran}F^*$, this also holds for $YF^*$.
For $j\notin A$, expansion in label $j$ and (4) give the first
equality below for any class, and the second for a saturated class.
$$
2S_j u=\tfrac12u-\sum_p\sigma_{jp}(b_p-c_p)
=\tfrac12u-YF^*(e_j\otimes u).
\tag{7}
$$
This proves the claim, as $S_j E=0$ for $j\in A$. If every class
were saturated, each $S_j$ would therefore preserve the range of $Q$
and its nonzero orthogonal complement. There the $S_j$ would be
projections summing to $I/2$, impossible.

For $j\notin A$ one has $Q_A S_j Q_A=Q_A/4$ whether or not $A$ is
saturated, since the triples through $j$ pick one member of each
complementary pair. To bound the dimensions of the above inclusions,
let $D$ be the matrix with the singleton rays as columns and $D_j$ its
block for label $j$. Then $DD^*=S$ and $N=I-D^*S^{-1}D$ is a projection
of rank $q-d/2$. As $S^{-1}=2I-\tfrac43Q$,
$$
 D_j^*Q D_j\succeq\tfrac34 I,\qquad
 \sum_j\dim(\operatorname{ran}S_j\cap\operatorname{ran}Q)\le3(q-d/2).
\tag{8}
$$
Indeed the $j$th diagonal block of $N$ is $\tfrac43D_j^*Q D_j-I$,
which has eigenvalue $1/3$ on the preimage of that intersection.
A saturated class of rank two therefore requires $q-d/2\ge4$,
since the six images $S_j E$, $j\notin A$, each contribute two
dimensions to the sum.

**Step 3. A trace bound on the active planes.** For each active
split take an orthonormal eigenbasis for the positive part of $X_p$.
For each eigenvector $u$ in that basis, with eigenvalue $w>0$, set
$$
 z=(b_p+c_p)/\sqrt{3w},\qquad y=(b_p-c_p)/\sqrt w .
$$
Together these pairs form an orthonormal basis of a $2n_A$-dimensional
space $U$ by Step 1. The eigenvectors may differ between splits.

Every quintuple class $F$ with $|F\cap A|\le2$ is orthogonal to $U$.
Indeed, in $Q_F(\sum_B P_B)Q_A=0$ at most one term can contribute,
since at most three labels lie outside $A\cup F$. Thus each term is zero.
Let $Q'$ be the sum of classes $F$ meeting $A$ in at least three
labels, including $A$. On $U$ the maps $Q$ and $Q'$ coincide.
The operator $R=\sum_{D\subset A,\ |D|=3}P_D$ is a projection,
since any two such triples intersect, and $Q'R=0$.

For an active split, write $b=b_p/\sqrt{w}$, $c=c_p/\sqrt{w}$,
$w=w_p$. We have $\langle b,c\rangle=1/2$ and
$Q_A b=Q_A c=\sqrt w\,u$. Between $b,c$ the only possible contributors
to (4) are $Q_A$, $P_B,P_C$, and the terms of $R$. Thus
$$
\langle b,Q'c\rangle=w,\qquad \langle b,Rc\rangle=\tfrac34-2w.
$$
It follows that
$$
3\langle z,(Q'+R)z\rangle-\langle y,(Q'+R)y\rangle=3-4w.
$$
Since $Q'+R\preceq I$, this gives $v=\langle y,Qy\rangle\le4w$.
The analogous identity for $Q'$ alone yields
$$
\langle z,Qz\rangle+\langle y,Qy\rangle
=\tfrac43(w+v)\le\tfrac{20}3 w .
$$
Summing and using $\sum_{p}\operatorname{tr} X_p=3r_A/4$ proves
$$
\operatorname{tr}(P_U Q)\le5r_A,\qquad q\le5r_A+d-2n_A .
\tag{9}
$$

**Step 4. Excluding rank-two classes.** For any nonzero class $A$
let $V_A:E^{\oplus6}\to\mathbb C^d$ have block columns
$2S_j|_E$ for $j\notin A$, where $E=\operatorname{ran}Q_A$.
These are isometries by Step 2. Thus $V_A V_A^*\preceq S$.
By (7) and the orthogonal planes of Step 3 its Gram matrix is
$$
 G_A=V_A^*V_A=\tfrac14 J_6\otimes I_E+
 \sum_p \sigma_p\sigma_p^*\otimes X_p\preceq\tfrac32 I .
\tag{10}
$$
Write $V_A=D W_A$, where the $j$th block column of $W_A$ is
$2D_j^*|_E$ supported on singleton block $j$. These columns define
an isometry $W_A$. Put $k=q-d/2$, the rank of $N$. Then
$$
 I-V_A^*S^{-1}V_A=W_A^* N W_A,\qquad
 \delta_A=\operatorname{tr}(W_A^*NW_A)\le k,\qquad
 \sum_A\delta_A\le4k .
\tag{11}
$$
Indeed $\sum_A W_AW_A^*$ has diagonal blocks $4D_j^* Q D_j\preceq4I$
and zero off-diagonal blocks.

Let $x_A=\sum_p\operatorname{tr}(X_p^2)$. On the space perpendicular
to constant blocks the eigenvalues $\lambda$ of $G_A$ have sum
$9r_A/2$ and sum of squares $32x_A+9r_A/4$ by (10), since distinct
sign vectors have inner product of modulus two. On a unit eigenvector
the quadratic form of $W_A^*NW_A$ is at least
$\max(0,1-2\lambda)$ by $S^{-1}\preceq2I$. For
$0\le\lambda\le3/2$ this lower bound is at least
$\tfrac43(\lambda-\tfrac12)(\lambda-\tfrac32)$. Thus
$$
 \delta_A\ge\tfrac43(32 x_A-3r_A),
 \qquad x_A\ge (3r_A/4)^2/n_A.
$$
An unsaturated rank-two class would have $n_A=9$, $d=18$, hence
$\delta_A\ge8/3$. But (9) gives $q\le10$, $k\le1$, a contradiction.
By Step 2 some class is unsaturated, so there is an unsaturated
rank-one class.

**Step 5. Five active splits are impossible at a rank-one class.**
For such a class let $u$ be its root, a unit vector
spanning its range. Here $m=n_A$ counts the active splits and
$G_A=\tfrac14 J_6+\sum_p w_p\sigma_p\sigma_p^*$.
Suppose there were five active signs, assembled as columns of $M$.
Orient each to be positive on a fixed label and encode the other
two positive positions by an edge on the five remaining labels.
The five edges give either a disconnected graph with one isolated
vertex or a connected graph with one cycle. The table follows by
computing the characteristic polynomial of $M^*M$, with diagonal six and off-diagonal
entries two for incident edges and minus two otherwise.

| graph of the five edges | characteristic polynomial |
|---|---|
| $K_4$ minus an edge plus an isolated vertex, or a four-cycle with a leaf | $t(t-8)^2(t^2-14t+32)$ |
| triangle with two leaves at one vertex, or triangle with a two-edge tail | $(t-12)(t-4)^2(t^2-10t+8)$ |
| triangle with two leaves at different vertices, or a five-cycle | $(t-6)(t^2-12t+16)^2$ |

In the first case, four columns can be reoriented to have pairwise
inner product $-2$. In the graph these are the edges of a four-cycle,
with alternating signs. They form a tight frame of bound eight on
their three-dimensional span. The fifth column projects onto this
span with squared norm $4\cdot 2^2/8=2$. In the direction of that
projection each of the five columns has squared inner product two.
Thus the Rayleigh quotient in (10) is $2\sum_p w_p=3/2$.
But the fifth column has a nonzero component orthogonal to the span,
so this direction cannot be an eigenvector at positive fifth weight.

In the second case four signs can be oriented with all mutual inner
products two. Use the four edges meeting one vertex, or the triangle
and the negatively oriented final edge of its tail. In the direction
of their sum each of the four signs has squared inner product three.
This gives a Rayleigh quotient at least $3(3/4-3/16)>3/2$.

In the last case the projector onto the top eigenspace of $M^*M$
has constant diagonal $2/5$. It is a quadratic polynomial in that
matrix, whose first and second powers have constant diagonal.
Consequently the mean of the two Rayleigh quotients on the
corresponding left singular subspace is
$(6+2\sqrt5)(3/4)/5>3/2$. This proves the impossibility.

Consequently some rank-one class has at least six active splits,
giving $q\le d-7$ by (9). This excludes saturated rank-two classes
too, since they require $q-d/2\ge4$ by (8), and $d\le18$. Thus all
nonzero quintuple classes are lines and $d\in\{14,16,18\}$.

**Step 6. An equality case.** If $q=5+d-2m$ for a rank-one root, the
$m$ active signs span at most four dimensions. To prove this,
suppose instead they span five. Write $z_p,y_p$ for the vectors of
Step 3, with the same unit $u$ in each split, so
$u=\sum_p 2\sqrt{w_p/3}\,z_p$ by (4).
Let $v_p=\langle y_p,Qy_p\rangle$. Equality in (9) gives
$U^\perp\subseteq\operatorname{ran}Q$, so $Q$ preserves $U$.
In every plane, equality forces $v_p=4w_p$, $Ry_p=0$ and
$(Q'+R)z_p=z_p$. Consequently $\langle y_t,Qz_p\rangle
=\langle y_t,(I-R)z_p\rangle=0$ for all $t,p$.
Thus $Q$ preserves the separate spans $Z$ of the
$z_p$ and $Y$ of the $y_p$. Its traces there are two and three,
respectively. On $Z$ its range is spanned by $u$ and one other unit
vector $z'$ orthogonal to $u$. Its coordinates satisfy
$$
 |z'_p|^2=\langle z_p,Qz_p\rangle-|\langle z_p,u\rangle|^2
 =\tfrac43 w_p>0 .
$$

Consider any other quintuple ray $f$ of class $F$. Its projection
onto $Z$ is $a_f z'$ for a scalar $a_f$. Choose any $j\in F\setminus A$.
For every active split, $f$ is orthogonal to the one of $b_p,c_p$
whose triple contains $j$. Therefore
$$
P_Y f=-\sqrt3\,a_f h_j,\qquad
h_j=\sum_p \sigma_{jp}z'_p y_p .
$$
Put $t_j=\sum |a_f|^2$ over rays assigned to $j$. Summing their
rank-one projectors on $Z\oplus Y$ gives
$$
\sum_j t_j=1,\qquad \sum_j t_j h_j=0,\qquad
3\sum_j t_j |h_j\rangle\langle h_j|=Q|_Y .
\tag{12}
$$
In particular, the rows on the positive $t_j$ span exactly three
dimensions, since all $z'_p$ are nonzero. There must be at least four
such rows by the positive dependence. But if all six rows span five
dimensions, the only linear dependence up to scale is their sum, since
each column is balanced. Thus (12) would require all six rows to occur,
a contradiction.

If $q=d-7$, all roots would have four or six active splits by
(9) and Step 5. In both cases the sign rank would be at most four,
giving $\operatorname{rank}V_A\le5$ and $\delta_A\ge1$. By (11)
this requires $q\le4k$, impossible for $(d,q)=(14,7),(16,9)$ or
$(18,11)$. We are left with
$$
 (d,q)=(16,8),\ (18,9),\ (18,10).
$$
Here $k=0$ or $1$. A saturated line would have
$\delta_A\ge2$ by Step 4, so all roots have at least six active
splits. There can be seven only for $(18,9)$ by (9). This would give
the equality case just proved, so $\delta_A\ge1$ despite $k=0$.
Every root therefore has exactly six active splits.

**Step 7. A possible exceptional trine.** If $k=0$, let $J$ be the
empty set and $T$ the zero space. If $k=1$, write $N=nn^*$ with
$n$ a unit vector, and let $n_j$ be its block on singleton label $j$.
If $c_j$ counts the quintuple rays carrying $j$, tracing the diagonal
block of $N$ gives
$$
 \|n_j\|^2=(q-c_j)/3-\operatorname{rank}S_j .
$$
Indeed $\operatorname{tr}(Q S_j)=(q-c_j)/4$ by Step 2. Each squared
norm is therefore a multiple of $1/3$ and at most $1/3$ by the
diagonal block formula in Step 2. Let $J$ be the set of the three
labels with positive norm. For $j\in J$, $r_j=\sqrt3 D_j n_j$ is a
unit vector in $\operatorname{ran}Q$ by that same formula. The three
vectors sum to zero since $Dn=0$, and have mutual inner products
$-1/2$ by the off-diagonal block identity
$n_j n_l^*=-D_j^* S^{-1} D_l$ for $j\ne l$. They span a trine plane
$T$. All other singleton directions, after taking the orthogonal
complement of each $r_j$ within its block, are orthogonal to $T$ by
the same off-diagonal identity.

In both cases let $Q_0=Q-P_T$ and $S_j^0=S_j-P_{r_j}$, with the
subtraction omitted when $j\notin J$. On $\operatorname{ran} Q_0$,
$$
 M_j=\tfrac43 Q_0 S_j^0 Q_0
$$
are projections summing to $2I$. We extend each by zero on the orthogonal complement of this space. In fact $S_j^0 Q_0 S_j^0=3S_j^0/4$
by the diagonal formula of Step 2, and the sum follows from (4).
For each root $u$, define $a_j=2\langle u,r_j\rangle/\sqrt3$ on
$J$ and zero otherwise. Entries on $A$ are zero, so we view $a$
as a vector on the six labels outside $A$. Then
$$
 V_A^* S^{-1}V_A=I-aa^*,\qquad
 \sum_j a_j=0,\qquad |a_j|\le1/\sqrt3 .
\tag{13}
$$
This follows from (11), the trine sum and $\|S_j u\|\le1/2$.

**Step 8. The six active splits are determined by a matching.**
The six active sign columns have rank five. Otherwise $V_A$ has a
kernel by (10), and by (13) a kernel vector is supported on at most
three labels, with entries summing to zero. This gives an affine dependence
between at most three real rows of the sign matrix, taking real or
imaginary parts if needed. Distinct
sign vectors cannot be collinear in threes, and no two rows coincide
since only four of the ten splits keep two given labels together.

We give the short classification of six columns up to permuting
labels and reversing signs. Orient all columns positive on label
$0$, and record the other two positive positions as an edge on
$\{1,2,3,4,5\}$. The four omitted edges give six graph types.
These consist of the three trees, a triangle and an edge, or one of
two connected four-vertex unicyclic graphs with an isolated vertex. The table lists representatives. A
permutation string gives the successive images of $0,1,\ldots,5$.
After relabelling a triple, take its complement if necessary so that
it again contains zero.

| Omitted edges | Consequence |
|---|---|
| 15 25 35 45 or 12 13 23 45 | The four omitted columns can be oriented with all mutual inner products $2$. |
| 12 14 23 34 | They can be oriented with all mutual inner products $-2$. |
| 23 24 34 45 | Relabel by 013452 to obtain 25 34 35 45. |
| 15 24 34 45 | Relabel by 203415 to obtain 25 34 35 45. |
| 12 15 23 34 | Relabel by 304125 to obtain 25 34 35 45. |

The ten signs have outer products summing to $12I$ on the space
perpendicular to constants, by symmetry and trace. In the first row
the omitted Gram matrix has largest eigenvalue twelve, leaving
active rank at most four, impossible.

For the last three rows the active columns after relabelling are
12 13 14 15 23 24. Put $x=w_{12}+w_{15}$, $y=w_{23}+w_{24}$.
The vector $v=(3,-3,-2,0,0,2)$ has inner products
$(-4,0,0,4,2,2)$ with these columns. By (13) and $S^{-1}\preceq2I$,
$$
 v^*G_A v\ge (26-|v^*a|^2)/2\ge7.
$$
Indeed $|v^*a|\le6/\sqrt3$ by subtracting the median of the at
most three coordinates of $v$ on the support of $a$ and using
$\sum a_j=0$. On the other hand applying $G_A\preceq3I/2$ to
$(-2,2,-3,0,0,3)$ and $(2,2,-1/2,-3/2,-3/2,-1/2)$ gives
$$
 36x+100y\le39,\qquad 49x+25(3/4-x-y)\le39/2.
$$
These give $x\le7/22$, while $y\le3/8$ by (6). Hence
$v^*G_Av=16x+4y<7$, a contradiction.

Only the second row of the table remains. Orient its four omitted
columns with all mutual inner products $-2$.
The four resulting columns sum to zero. Each row is therefore a
balanced sign pattern on four positions. Up to sign there are three
such patterns, mutually orthogonal. Since the three nonzero singular
values squared are eight, each pattern occurs twice, and the two
occurrences must be opposite since the columns sum to zero down
their rows. This pairs the six labels. The four omitted splits are
exactly those separating every pair. Each active split separates
one pair and leaves the other two pairs intact.

Number the three matched pairs cyclically modulo three. The two
splits separating pair $i$ have positive triple consisting of one
endpoint $i+$ or $i-$ together with the whole pair $i+1$. The
negative triple contains the opposite endpoint and pair $i-1$.
Let $B$ be the two-dimensional space of vectors constant on each
pair and perpendicular to the constant vector. Each active sign
projects to $B$ with squared norm four, so $G_A$ has trace three
on $B$. Therefore $G_A$ acts by $3/2$ on $B$, and also on the
constant vector. Each active weight is $1/8$. Indeed the cross
entry from the unit difference in pair $i$ to $B$ vanishes, forcing
the two weights splitting that pair to agree. The three projected
directions in $B$ form a trine, so the three weight sums agree too
by linear independence of the three trine projectors.
Thus $G_A$ acts by $1/2$ on the three pair differences.

**Step 9. Orthogonal subspaces for matched pairs.** Since
$S^{-1}\succeq 2I/3$, (13) implies that $a$ is perpendicular to
the vectors constant on pairs. Its nonzero entries, if any, are
therefore opposite entries on a single matched pair inside $J$.
For each matched pair $j,l$, we claim
$$
 M_j u=M_l u .
$$
Indeed for $v=(e_j-e_l)/\sqrt2$ we have $\|V_Av\|^2=1/2$ and
$\|Q V_Av\|^2=(3/4)|a^*v|^2$ by (13). If this is nonzero, both
labels are in $J$ and $\langle r_j,u\rangle=-\langle r_l,u\rangle$.
Then $P_T V_Av=\sqrt2\langle r_j,u\rangle(r_j+r_l)$ has squared
norm $(3/4)|a^*v|^2$ as well. Hence $Q_0 V_Av=0$ in all cases,
which gives the claim.

The spaces $E_{jl}=\operatorname{ran}M_j\cap\operatorname{ran}M_l$
for distinct unordered pairs are mutually orthogonal, since every
other $M_i$ vanishes on $E_{jl}$. Each root $u$ has the decomposition
$$
 u=P_Tu+\sum_{\{j,l\}\text{ matched}} M_j u .
\tag{14}
$$
Indeed $\sum M_j=2Q_0$ on the whole space and $M_j u=0$ on
labels in $A$. If the matching of $u$ has no pair contained in $J$,
then $a=0$ and $P_Tu=0$.

**Step 10. Every matching has a pair contained in $J$.**
Suppose instead that a root $u$ has no such pair. We will need
contacts at all six labels of its matching. Use the sign orientations
from Step 8. Write $y_{i+},y_{i-}$ and $z_{i+},z_{i-}$ for the plane
vectors of Step 3 indexed by the two splits of pair $i$, and put
$$
 e_i=(y_{i+}+y_{i-})/\sqrt2,\quad
 h_i=(y_{i+}-y_{i-})/\sqrt2,\quad
 g_i=(z_{i+}+z_{i-})/\sqrt2,\quad
 d_i=(z_{i+}-z_{i-})/\sqrt2 .
$$
Here $a=0$, so $V_A^*S^{-1}V_A=I$.
The images under $V_A$ of pair differences are orthogonal to the
range of $Q$, and the images of pair sums lie in its range, using
the eigenvalues $1/2,3/2$ of $G_A$. Applying (7) with all
$w_p=1/8$ gives
$$
 Qh_i=0,\qquad H=\operatorname{span}\{e_i-e_j:i,j=1,2,3\}
 \subseteq\operatorname{ran}Q .
$$

Assign each other root $f$ of class $F$ to any one label
$\ell\in F\setminus A$, say endpoint $i+$ or $i-$.
The coefficients on $y_{t+},y_{t-}$ agree for each $t$, since
$Qh_t=0$. Also $\langle S_\ell u,f\rangle=0$. By (7) the
coefficients of $f$ on $e_{i+1},e_{i-1}$ are therefore equal.
Call them $b_f$ and write $a_f$ for the coefficient on $e_i$.
Then
$$
 P_H f=(a_f-b_f)k_i,\qquad k_i=P_H e_i.
$$
Since $f$ is orthogonal to the triple containing $\ell$ in each
split, its $z_p$ coefficient is $-\sigma_{\ell p}/\sqrt3$ times
its $y_p$ coefficient. Hence its coefficients on $g_{i+1},g_{i-1}$
are opposite, each $\pm b_f/\sqrt3$ with signs fixed by $i$,
and its coefficient on $g_i$ is zero. Its only possible nonzero
$d$ coefficient is on $d_i$ and equals $\mp a_f/\sqrt3$ according
to the assigned endpoint.

For each $t$, expand $0=P_H Qg_t$ in the orthonormal quintuple
rays. Only the two groups assigned to pairs $i\ne t$ contribute,
in the two independent directions $k_i$. Thus for every $i$,
$$
 \sum_{f\text{ assigned to pair }i}(a_f-b_f)\overline{b_f}=0.
$$
Also $P_H QP_H=P_H$. The three rank-one operators
$|k_i\rangle\langle k_i|$ are linearly independent and sum to
$P_H$, so in each group $\sum |a_f-b_f|^2=1$.
It follows in each group that
$1=\sum |a_f|^2-\sum|b_f|^2$. Bessel's inequality on $e_i$ gives
$\sum|a_f|^2\le1$, so all $b_f$ vanish. Expanding $0=P_H Qd_i$
now shows that the two endpoints of pair $i$ each receive total
$|a_f|^2$ equal to $1/2$.

For each endpoint $\ell$ there is consequently an assigned $f$
with $a_f\ne0$. Such $f$ has nonzero inner product with $S_j u$
for every $j$ in the other two pairs by (7). It cannot carry both
labels in pair $i$, since this would force orthogonality to both
triples of a split separating that pair, contradicting $a_f\ne0$.
Hence $F\setminus A=\{\ell\}$.

Choose the endpoint $\ell$ so that its partner is outside $J$,
possible by assumption. Denote the three matched pairs of $u$
by $a,b,c$, with $\ell\in a$. The above $f$ has nonorthogonal
components with $u$ in $E_b$ and $E_c$. Indeed $P_Tu=0$ and
$\langle M_j u,M_j f\rangle=\tfrac43\langle S_j u,f\rangle$.
By (14) its matching must therefore be $a',b,c$, with $a'$
sharing the partner of $\ell$ with $a$. Thus $a'$ is not contained
in $J$, so $P_Tf=0$ as well.

Let $u_a$ and $f_b$ denote the components in $E_a,E_b$.
Here $\|u_a\|^2=1/3$ since $P_Tu=0$ and
$\langle u,M_j u\rangle=(4/3)\langle u,S_j u\rangle=1/3$
for $j\in a$.
In $0=\langle u_a,f_b\rangle=\sum_g\langle u_a,g\rangle
\langle g,f_b\rangle$, summed over the quintuple roots, the term
$g=u$ is nonzero. Any other nonzero term requires a root $g$
using $a,b$. Since $g$ and $f$ have nonorthogonal components in
$E_b$ and $P_Tf=0$, they must share a second pair. It cannot be
$a'$, which overlaps $a$, or $c$, which would give $g$ exactly
the matching of $u$ and thus the same quintuple class. This is
the desired contradiction.

**Step 11. Final count.** Step 10 already rules out $J=\varnothing$.
Thus $q=10$ and $J$ contains three labels. Each root has exactly
one pair inside $J$. For such a root, the other two contributions
in (14) each have squared norm $1/3$ by Step 2. If its special
pair is $\{j,l\}$ with remaining special label $t$, then
$P_Tu$ is perpendicular to $r_t$ by Step 9. The three lines in
$T$ perpendicular to the trine lines form another trine.
The sum of the projected root projectors on $T$ is $I_T$,
so the total squared projection of roots in each of the three
groups on $T$ is $2/3$, by independence of the trine projectors.
For the group matched at $\{j,l\}$ the total squared projection
onto $E_{jl}$ is $\dim E_{jl}$ by (14) and completeness in
$\operatorname{ran}Q$. These two components together contribute
$1/3$ per root. Thus each group has $3\dim E_{jl}+2$ roots.
The three counts must sum to a multiple of three, whereas
$q=10$. This proves the proposition. ∎

The optional [sign table check](parity_signs.py) reproduces the two finite tables, the relabellings and the three test vectors using SymPy.

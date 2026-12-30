# Parity bounds for four covering bases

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

**Proposition (eleven labels require dimension at least sixteen).** In the
setting of the preceding proposition, an odd-incidence family of eleven
contained bases requires $d\ge16$. The count is after toggling the four
disjoint covers. Thus in dimensions six through fourteen a parity proof
requires at least thirteen labels after toggling.

*Proof.* The same weighted resolution now has right side $\tfrac72 I$.
Weights are at most three. A ray of weight three would have seven labels,
so a triangle through it in the positive-weight support would require
$7+3+3>11$ labels. The preceding matrix-element argument rules this out.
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
$7/2-2-1=1/2$. As before,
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
$I$, and $Q_Fu=0$ for $F\ne A$, the same signed calculation gives
$$
L_pu=-\frac12\sum_t\langle\sigma_p,\sigma_t\rangle
(b_t-c_t),\qquad
\frac94\ge \|L_pu\|^2=\frac34+8w_p .
\tag{6}
$$
The inequality uses $-\tfrac32 I\preceq-S\preceq L_p\preceq S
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
Suppose henceforth that $d\le14$. Every nonzero $Q_A$ has rank one.
Fix a unit $u$ spanning it, and let $m$ count its active splits.

**Step 2. A trace bound on the active planes.** Put
$$
 z_p=(b_p+c_p)/\sqrt{3w_p},\qquad
 y_p=(b_p-c_p)/\sqrt{w_p}
$$
for active splits. They form an orthonormal basis of a $2m$-dimensional
space $U$, and $u=\sum_p 2\sqrt{w_p/3}\,z_p$ by (4).

Every quintuple class $F$ with $|F\cap A|\le2$ is orthogonal to $U$.
Indeed, in $Q_F(\sum_B P_B)Q_A=0$ at most one term can contribute:
at most three labels lie outside $A\cup F$. Thus each term is zero.
Let $Q'$ be the sum of classes $F$ meeting $A$ in at least three
labels, including $A$. On $U$ the maps $Q$ and $Q'$ coincide.
The operator $R=\sum_{D\subset A,\ |D|=3}P_D$ is a projection,
since any two such triples intersect, and $Q'R=0$.

For an active split, write $b=b_p/\sqrt{w_p}$, $c=c_p/\sqrt{w_p}$,
$w=w_p$. We have $\langle b,c\rangle=1/2$ and
$Q_A b=Q_A c=\sqrt w\,u$. Between $b,c$ the only possible contributors
to (4) are $Q_A$, $P_B,P_C$, and the terms of $R$. Thus
$$
\langle b,Q'c\rangle=w,\qquad \langle b,Rc\rangle=\tfrac34-2w.
$$
It follows that
$$
3\langle z_p,(Q'+R)z_p\rangle-\langle y_p,(Q'+R)y_p\rangle=3-4w.
$$
Since $Q'+R\preceq I$, this gives $v_p=\langle y_p,Qy_p\rangle\le4w$.
The analogous identity for $Q'$ alone yields
$$
\langle z_p,Qz_p\rangle+\langle y_p,Qy_p\rangle
=\tfrac43(w+v_p)\le\tfrac{20}3 w .
$$
Summing and using $\sum w_p=3/4$ proves
$$
\operatorname{tr}(P_U Q)\le5,\qquad q\le5+d-2m .
\tag{7}
$$
In particular $m\le6$ in the dimensions under consideration.

**Step 3. The equality case of (7).** Suppose $q=5+d-2m$ and $m\ge5$.
Then $U^\perp\subseteq\operatorname{ran}Q$, so $Q$ preserves $U$.
In every plane, equality forces $v_p=4w_p$, $Ry_p=0$ and
$(Q'+R)z_p=z_p$. Thus $Q$ preserves the separate spans $Z$ of the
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
\tag{8}
$$
In particular the rows of the six-by-$m$ sign matrix on the positive
$t_j$ span exactly three dimensions. At least four rows are needed
because of the positive dependence. There can be no more than four.
Indeed, any five rows span the full row space since the six sum to
zero. Any five distinct sign columns already have rank at least four
by the table in Step 4. Thus there are exactly four positive weights.

For those four indices, the matrix with columns $\sqrt{3t_j}h_j$ has
Gram matrix a rank-three projection by (8), with kernel spanned by
the unit vector $(\sqrt{t_j})$. Its diagonal gives $3t_j=1-t_j$.
Hence each active split divides these four labels two against two.
There are three such patterns up to sign. In (8) conjugate by the
coordinate phases of $z'$ or just take matrix entries: columns of
signs for different patterns on these four labels are orthogonal,
and within a pattern they agree up to sign. Consequently the three
pattern blocks of $Q|_Y$ each have rank one, with trace
$3\sum_{p\text{ in pattern}} |z'_p|^2=4\sum_{p\text{ in pattern}}w_p=1$.
As $w_p\le3/16$, each pattern requires at least two splits.
Thus $m=6$, and the six sign columns have rank at most four: on the
chosen four labels they sum to zero down each column, as they do on
the remaining two labels.

**Step 4. The singleton frame has limited nullity.** Let $D$ be the
matrix with the singleton rays as columns and write $D_j$ for its
block belonging to label $j$. Thus $DD^*=S$ and
$N=I-D^*S^{-1}D$ is a projection of rank $q-d/2$. For each of the
$q$ quintuple roots $u$, form $V_u$ with columns $2S_j u$, $j\notin A$.
Each column is a unit vector since the triples through $j$ pick one
member of each complementary pair and $\sum_p X_p=3Q_A/4$.
Write $V_u=D W_u$, where the $j$th column of $W_u$ is $2D_j^*u$
supported on block $j$. The columns of $W_u$ are orthonormal. Hence
$$
I-V_u^*S^{-1}V_u=W_u^*NW_u\succeq0,\qquad
\sum_u\operatorname{tr}(I-V_u^*S^{-1}V_u)\le4(q-d/2).
\tag{9}
$$
Indeed $\sum_u W_uW_u^*$ has diagonal blocks $4D_j^* Q D_j\preceq4I$
and zero off-diagonal blocks.

By the label identities and (4),
$$
2S_j u=\tfrac12u-\sum_p\sigma_{jp}\sqrt{w_p}\,y_p,
\qquad V_u^*V_u=\tfrac14 J_6+\sum_p w_p\sigma_p\sigma_p^* .
\tag{10}
$$
In particular if $q=d/2$, (9) makes $V_u$ injective, so the active
signs must span the five-dimensional space perpendicular to the
constant vector.

If $m\le5$, we claim
$\operatorname{tr}(I-V_u^*S^{-1}V_u)>2/3$.
Extend to five distinct sign columns $M$ if necessary.
On the space perpendicular to constants, (10) gives
$V_u^* S^{-1}V_u\preceq 2V_u^*V_u\preceq(3/8)MM^*$.
The following table gives the characteristic polynomials of $M^*M$.
Orient each column to be positive on a fixed label, and encode the
other two positive positions by an edge on the five remaining labels.
The five edges give either a disconnected graph with one isolated
vertex or a connected graph with one cycle. The table follows by
taking the determinant with diagonal six and off-diagonal entries two
for incident edges and minus two otherwise.

| graph of the five edges | characteristic polynomial |
|---|---|
| $K_4$ minus an edge plus an isolated vertex, or a four-cycle with a leaf | $t(t-8)^2(t^2-14t+32)$ |
| triangle with two leaves at one vertex, or triangle with a two-edge tail | $(t-12)(t-4)^2(t^2-10t+8)$ |
| triangle with two leaves at different vertices, or a five-cycle | $(t-6)(t^2-12t+16)^2$ |

In the first case a zero eigenvalue gives deficit at least one.
In the second the smallest eigenvalue is $5-\sqrt{17}$, giving
$1-(3/8)(5-\sqrt{17})>2/3$. In the third the two smallest eigenvalues
are $6-2\sqrt5$, giving $2(1-(3/8)(6-2\sqrt5))>2/3$.

**Step 5. Finish.** By (7), a root with six active splits requires
$d=14$, $q=7$ and equality in (7). But Step 3 then gives sign rank
at most four, contradicting Step 4. Thus $m\le5$ everywhere.
If every root had exactly four active splits, all four $w_p$ would
be $3/16$ and equality would hold in (6) on each active split.
Then $L_pu\in\operatorname{ran}Q$, since the spectral support of
$u$ for $L_p$ would lie at $\pm3/2$, where the bound
$-S\preceq L_p\preceq S$ forces $S$ to act by $3/2$.
The rows of the sign matrix span the same row space as its Gram
matrix, so (6) and (10) would give $S_j u\in\operatorname{ran}Q$
for all $u,j$. Every $S_j$ would preserve $\operatorname{ran}Q$
and hence its nonzero orthogonal complement. There they would be
projections summing to $I/2$, impossible.

Some root therefore has five active splits. By Step 3 equality in
(7) is impossible for this root, so $q\le d-6$. But summing the
strict deficit bound from Step 4 in (9) gives
$2q/3<4(q-d/2)$, or $q>3d/5$. Together these imply $d>15$,
contradicting $d\le14$. ∎

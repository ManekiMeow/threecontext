# A three-coordinate transition in dimensions up to eight

**Proposition (computer-assisted).** Suppose four disjoint orthonormal bases in dimension $d\le 8$ have no transition support smaller than three. If some transition support has size three, their union admits a KS colouring.

The proof works over the complex numbers. Its only computer step checks twenty-one integer certificates in [check.py](check.py).

## Local constraints

Fix a unit ray $w$ in the first basis seeing precisely $b_1,b_2,b_3$ in the second, where seeing means having nonzero inner product. Write $C,D$ for the rays seeing $w$ in the third and fourth bases. Set
$$
q_i=P_{b_i}w,\qquad q_I=\sum_{i\in I}q_i,\qquad
x(S)=\sum_{s\in S}P_s w .
$$
For each nonempty $I\subseteq\{1,2,3\}$ let $\mathcal F_I$ consist of pairs $U\subseteq C$, $V\subseteq D$ such that $U\perp V$, the union $U\cup V$ is orthogonal to every $b_j$ with $j\in\{1,2,3\}\setminus I$, and
$$
 x(U)+x(V)=q_I.
$$
This includes all constraints needed for a colouring through $w$. Indeed any contained basis missing $w$ expands $w$ using only the $b_j$ and members of $C,D$. Taking $I$ to be the omitted indices gives the displayed equation. The case $I=\varnothing$ needs no test since every $b_i$ is then included.

Consequently it suffices to find pairwise nonorthogonal $b_i,c,d$ with $c\in C,d\in D$ such that for every $I$ containing $i$ and every $(U,V)\in\mathcal F_I$, either $c\in U$ or $d\in V$. Setting $w,b_i,c,d$ to one then hits every contained basis exactly once.

## Reducing each family to a short chain

Order pairs in the same family by inclusion of $U$. For any two of them,
$$
 x(U\setminus U')=x(V'\setminus V),\qquad
 x(U'\setminus U)=x(V\setminus V').
$$
Indeed the differences between the two sides of each identity are equal, and orthogonality within the covers and within the two pairs makes the differences orthogonal to one another. Hence inclusion on the $U$ side is equivalent to reverse inclusion on the $V$ side. The two pairs $(U\cap U',V\cup V')$ and $(U\cup U',V\cap V')$ belong to the same family. These identities also prove their vector equations, and orthogonality follows directly.

In any nonempty family keep a maximal chain, including its least and greatest elements. Hitting this chain by a nonorthogonal pair $c,d$ suffices to hit the family. For successive members $(U_-,V_-),(U_+,V_+)$ the two differences $U_+\setminus U_-$ and $V_-\setminus V_+$ are exchanged as a whole in every family member. To see this, intersect any member with the upper chain member in the order just defined, then take the join with the lower member. The result is one endpoint by maximality, proving the assertion. If $c$ is in the smallest $U$ by inclusion, or $d$ in the smallest $V$ by inclusion, we are done. Otherwise, as the chain increases, a hit by $d$ must change to a hit by $c$ at some step. They cannot both hit the same member by nonorthogonality. They thus occupy the two sides of that same exchange, which proves the claim.

Every step exchanges two nonempty subsets $C',D'$ with $h=x(C')=x(D')\ne0$. They contain at least four rays in total. Indeed one ray on each side would be a shared ray, and one against two would give a support of size at most two between the two covers.

* For a two-index family, every $U$ and $V$ has at most $d-3\le5$ members, since all are orthogonal to the remaining $b_j$ and its support in either full basis has size at least three. Disjoint exchanges along the chain therefore use at most ten rays in total. The chain has at most two steps, hence at most three members.
* For $I=\{1,2,3\}$ the endpoints are $(\varnothing,D)$ and $(C,\varnothing)$. At most sixteen rays can be exchanged, so there are at most three intermediate members. The endpoints are automatic.
* If $\mathcal F_{\{i\}}$ has two distinct members, one exchange gives a nonzero $h$ as above with every supported ray seeing $b_i$ and orthogonal to the other two $b_j$. For any required constraint $S=U\cup V$ with $i\in I$, we have
  $$
  \sum_{r\in S}\|P_rh\|^2
  =\langle h,x(S)\rangle
  =\langle h,q_I\rangle
  =\langle h,w\rangle
  =\|h\|^2 .
  $$
  The first equality holds because $P_r h$ equals $P_r w$ or zero on both covers. For the normalized state $h$ the two Born distributions admit a coupling on nonorthogonal $c,d$ by weighted Hall. Indeed the mass on any subset of one cover is at most the mass on its neighbours in the other, by orthogonal projection. The expected number of hits on $S$ is one, with at most one hit possible. All the finitely many constraints are therefore hit simultaneously with probability one. This gives a colouring, so in seeking a contradiction we need only consider singleton families of size zero or one.

Pad each nonempty two-index chain to three members by repetition. Use three slots for the full-index family, repeating an intermediate member or using a trivial endpoint as needed. In the checker the indices have bits $1,2,4$, so the three two-index labels are $3,5,6$ and the full label is $7$. Up to permuting the three indices, the possible lists of two-index families are $()$, $(3)$, $(3,5)$ and $(3,5,6)$. The choices of singleton families modulo the remaining permutations number $4,6,6,4$ respectively.

## One additional case split

For nineteen of the twenty label patterns the three-slot test below gives a contradiction directly. For the remaining pattern the singleton label is $1$ and the two pair labels are $3,5$. Here we first test **two** full-index slots, retaining three slots for each pair label. This gives another contradiction (file `333555177.json.gz`). These twenty tests already suffice through dimension seven.

Thus, in a hypothetical uncolourable union in the stated dimensions, **every** ray with support three on a second cover has three intermediate members in its full-index chain. This applies with any ordering of the covers. Four exchanges require at least sixteen rays. Consequently $d=8$, both other supports are full and each exchange uses exactly four rays.

In the first exchange let $C_1$ enter and $D_1$ leave. Every ray in $C_1$ is orthogonal to $D\setminus D_1$, and $D$ is the entire fourth basis. Hence $|D_1|\ge 3$, forcing $|C_1|=1$, $|D_1|=3$. The single ray in $C_1$ has support three in the fourth cover. Applying the preceding conclusion to this ray gives full support in the second cover, so it sees all three $b_i$. Reversing the chain gives the same conclusion for the last ray leaving $D$. These are exactly the rays with three memberships in the full-index chain on their respective sides.

The last certificate (`3335551777.json.gz`) uses three full-index slots and restricts those types with three full-index memberships to support $7$. This restriction is used only after the first twenty tests.

## Grouping rays by their memberships

The type of a ray consists of its nonempty support among the $b_i$ and its number of memberships in each retained chain. Memberships on $C$ are suffixes and on $D$ prefixes. A positive count for label $I$ requires that the support be contained in $I$. Include all such types, allowing empty classes. For type $a$, let $c_a$ and $d_a$ denote the sums $x$ of its two classes.

Suppose the required triple does not exist. Then $c_a$ and $d_b$ must be orthogonal whenever either test below succeeds.

1. Their memberships overlap in a slot, so the rays are orthogonal.
2. Some index belongs to both supports and every slot whose label contains that index is hit by one of the two types. A nonorthogonal pair here would give the required triple.

Both tests are symmetric in $a,b$. In each chain overlap means the two counts sum to more than its length. In the absence of overlap all slots are hit exactly when the sum equals the length.

Use the real part of the Hermitian inner product and replace the vectors by
$$
 \widehat c_a=(c_a,d_a)/\sqrt2,\qquad
 \widehat d_a=(d_a,c_a)/\sqrt2,\qquad
 \widehat q_i=(q_i,q_i)/\sqrt2.
$$
All slot equations still hold, as the second coordinate uses the reversed slot in the same chain. All required zeros still hold by symmetry. Put $p_a=\|\widehat c_a\|^2=\|\widehat d_a\|^2$, $z_i=\|q_i\|^2$, $X_{ab}=\langle\widehat c_a,\widehat d_b\rangle$, $Y_{ai}=\langle\widehat c_a,\widehat q_i\rangle=\langle\widehat d_a,\widehat q_i\rangle$. Then $X$ is symmetric, and $Y_{ai}=0$ outside the support of $a$. The vector sums over each cover equal $(w,w)/\sqrt2$, giving
$$
 \sum_a p_a=\sum_i z_i=1,\qquad X\mathbf1=Y\mathbf1=p,\qquad Y^T\mathbf1=z.
$$
With $P=\operatorname{diag}(p)$ and $Z=\operatorname{diag}(z)$, each slot with membership indicators $u,v$ and label indicator $t$ gives
$$
 Pu+Xv=Yt,\qquad Y^T(u+v)=Zt .
$$
These are its inner products with the $\widehat c_a$ and $\widehat q_i$. The Gram matrices of the differences divided by $\sqrt2$, and of the sums together with the $\widehat q_i$, give
$$
 P-X\succeq0,\qquad
 \begin{pmatrix}2P+2X&2Y\\2Y^T& Z\end{pmatrix}\succeq0.
$$
All scalar variables have absolute value at most one by their definitions.

## Integer certificate check

Write $Av=b$ for the scalar equations after omitting forced zeros, and $M_1(v),M_2(v)$ for the two matrix expressions. Each compressed JSON file contains an integer vector $y$ and two integer matrices $F_i$. The checker computes the integer coefficient vector $r$ in
$$
 r^Tv=y^TAv-\sum_{i=1}^2 \operatorname{tr}(F_i F_i^T M_i(v)).
$$
In each case $y^Tb+\sum_j|r_j|<0$. A realization would imply $-\sum_j|r_j|\le r^Tv\le y^Tb$, a contradiction. This proves the proposition.

Run `python check.py` in this directory. The standard library suffices. The four output columns are the label string, number of types, $y^Tb$, and $\sum_j|r_j|$. The largest case has 436 types. [build.py](build.py) is an optional numerical search that rounds matrix factors and checks each result before saving. To regenerate certificates copy the two scripts into an empty directory and run `python build.py` there. The saved files were obtained using NumPy 2.5.4, SciPy 1.18.1 and SCS 3.3.1.

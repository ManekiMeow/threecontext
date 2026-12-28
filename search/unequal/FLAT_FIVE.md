# Degree five between flat tens with arbitrary weights in the eleven

**Theorem.** In a positive three-context GHZ realization of sizes $10,10,11$, suppose both tens have all probabilities $1/10$. Every degree from either ten to the other is three or four, in any triangle-free extension. Two events in a ten have at most two common neighbors in the other ten. No restriction is imposed on the eleven probabilities beyond the GHZ hypotheses. The proof works in any dimension over either field.

Write $A,B$ for the tens and $C$ for the eleven. Use state-weighted vectors $f_i$ of squared norms $p_i$ summing to the unit state $\psi$ in each context. Use real parts of Hermitian products throughout. For a set $S$, write $F_S=\sum_{i\in S} f_i$.

## Equality at five

By the [leaf bound](../audit30/input/inputs.md) and [simplex inequality](SIMPLEX.md), each event in a ten has at least three neighbors in either direction. The [chain bound](CHAIN.md) forbids containment of one list in another in a ten. If $x\in A$ has neighbor masses $u,v$ toward $B,C$, the [sector bound](../audit30/input/inputs.md) gives
$$
10\ge 1/u+1/v+1/(1-u-v)\ge 1/u+4/(1-u).
$$
Hence $u\le1/2$. Suppose $x$ has degree five to $B$. Write
$$
U=N_B(x),\quad W=B\setminus U,\quad V=N_C(x).
$$
Then $u=1/2$, $v=1/4$. The entire squared norm of $f_x$ is accounted for by its projections on the orthogonal vectors $F_U,F_V,\psi-F_U-F_V$ with coefficients $1/5,2/5,-2/5$. Therefore
$$
5 f_x=3F_U+4F_V-2\psi=\psi-3F_W+4F_V. \tag{1}
$$
The probability cap $1/9$ applied to $V$ and its complement gives $3\le |V|\le 4$.

Pairing (1) with individual events gives
$$
(f_x,f_b)=1/50\quad(b\in U),\qquad
(f_b,F_V)=1/20\quad(b\in W),\qquad
(f_x,f_c)=2p_c/5\quad(c\in V).
$$
In particular every $b\in W$ sees $V$ and its complement. For $c\in C\setminus V$,
$$
(f_c,F_U)=2p_c/3,\qquad (f_c,F_W)=p_c/3. \tag{2}
$$

## Seven events outside V are impossible

Suppose $|V|=4$. Fix $c\notin V$ in $C$, of probability $q$. Write $a,u,v$ for its numbers of neighbors in $A,U,W$. All are positive by (2) and the state sums. The three neighbor sums and their remainder in $\psi$ are mutually orthogonal. Their products with $f_c$ are $q,2q/3,q/3,-q$, so $h=10-a-u-v>0$ and
$$
1/q\ge R=10/a+40/(9u)+10/(9v)+10/h.
$$
For positive integers with $a+u+v+h=10$ we have $R\ge55/6$. Thus each of the seven probabilities lies in $[21/220,6/55]$ since their sum is $3/4$. For $v\ge3$ one has $R>220/21$, impossible. For $v=2$ one has $R\ge85/9$, and even $R\ge19/2$ except at $(a,u,v)=(3,2,2)$. These elementary fraction comparisons are included in [the checker](flat_five.py).

In the exceptional case the four squared norms are $.3,.2,.2,.3$ and the products with $f_x$ are $0,.04,0,.06$. Subtract the projections onto these four vectors from $f_x,f_c$. The first residual has squared norm $.08$ and their product is $q/15$. Cauchy therefore improves the lower bound on $1/q$ by $1/18$, to $19/2$. Thus **every** $v=2$ event has $q\le 2/19$.

Every $b\in W$ sees at least two of the seven events. Otherwise its only contact $c$ would have $(f_b,f_c)=1/20$. For $v=1$ this contradicts (2). For $v=2$ split the two $W$ neighbors in the sector calculation. Their products are $1/20$ and $q/3-1/20$, giving
$$
q\ge (85/9)q^2+20(1/20-q/6)^2.
$$
This would give $10q^2-4q/3+1/20\le0$, which has negative discriminant.

There must therefore be at least ten incidences with $W$, hence at least three events with $v=2$. There are at most three because $4(2/19)+3(6/55)<3/4$. Every $b\in W$ now has exactly two contacts among the seven. The four $v=1$ events see four distinct members of $W$, since two at one member would contribute at least $2(21/220)/3>1/20$ there. The fifth member sees two of the three $v=2$ events. The remaining $v=2$ event sees two members each already seeing a $v=1$ event. By (2) the probabilities of these three events sum to $3(2/20)=3/10$. The other four contribute at most $2(6/55)+2(2/19)$, falling short of the required total. This contradiction used no matrix certificates.

## Restrictions from the marked row

Two small Gram tests below give the following local facts, independent of $|C|$.

* Every $z\in A\setminus\{x\}$ has $B$ degree three or four, with **exactly two** neighbors in $W$. Also
  $$
  0<(f_z,F_V)<1/25. \tag{3}
  $$
* Two members of $W$ each of degree four toward $A$ share an $A$ neighbor.

These facts hold at any degree-five row in either ten. In particular a degree-five row must have a common neighbor with every other row, since each has at least one neighbor in its five-element list.

## Three events in V are impossible

Suppose $|V|=3$. For $c\in V$ put $R_c=N_B(c)\subset W$. For the nine rows $z\ne x$ in $A$, draw a pair $T_z=N_B(z)\cap W$ on the five members of $W$, allowing repetitions. Each $z$ sees at least one $c\in V$ by (3), and then $T_z$ misses $R_c$. Conversely every $c\in V$ sees some such $z$, since $x$ contributes only $2p_c/5$ to its state sum. Thus $1\le |R_c|\le3$.

Every member of $W$ occurs in at least one $R_c$ and none occurs in all three, since each is in at least three of the $T_z$. If it occurs in two, the third set has size at most two. Indeed every pair $T_z$ at that member must avoid the third set. Size three would force the same partner in every such pair, giving a forbidden inclusion of $A$ lists.

A singleton $R_c$ gives $p_c\le1/25$. A size-two set gives
$$
p_c\le Q=(175-484/5)/868<.091
$$
by the [two-neighbor bound](DOUBLETON.md). A singleton would therefore force both other sets to have size three since $1/4-1/25-1/9>Q$. Its member could occur in neither other set by the preceding paragraph, forcing $p_c=1/20$ by its state sum, impossible.

Every size-two set must meet another set. Otherwise its two members each contribute $1/20$, exceeding $Q$ in total. If all three sets had size two, six incidences covering five members would leave one set disjoint. With two size-three sets, the size-two set cannot meet either, and three size-three sets cannot overlap at all. Hence exactly one set has size three. The two size-two sets cannot meet each other, so up to names the three sets are
$$
\{a_1,b_1\},\qquad \{a_2,b_2\},\qquad \{b_1,b_2,d\}.
$$

The event $c$ with the last set has $p_c\ge 1/4-2Q>1/15$. It needs at least two neighbors besides $x$. Otherwise its only such neighbor $z$ would have $T_z=\{a_1,a_2\}$, meeting both other sets, and
$(f_z,F_V)=(f_z,f_c)=3p_c/5>1/25$, contradicting (3). Thus $\{a_1,a_2\}$ occurs at least twice.

The only allowed partners of $b_i$ are $a_i,d$. The two $b_i$ therefore account for at least six separate pairs with multiplicity. Together with the two copies of $\{a_1,a_2\}$ this leaves room for at most one pair $\{a_i,d\}$. No member of $W$ has all four partners, so none can have degree five toward $A$ by the local facts with the tens exchanged. The nine pairs have degree sum eighteen, forcing three members of degree four and two of degree three. The three of degree four must form a triangle by the second local fact. The only possible triangle is $\{b_i,a_i,d\}$ for some $i$. But now the two $b_i$ account for at least seven pairs, which together with two copies of $\{a_1,a_2\}$ and the required $\{a_i,d\}$ exceed nine. This proves the theorem.

## Checking the local facts

Use ten times the real Gram matrix. All unmentioned products are free, every vector has norm at most one before scaling, and the [integer residual test](MODEL.md) therefore uses coordinate bound ten.

For the first test use $\psi,f_x,f_z$ and the three nonempty masks on $x,z$ in each target, omitting empty known cells. Put $e=d_B(z)$ and $m=|N_B(z)\cap U|$. By degree bounds and noncontainment, $3\le e\le5$ and $0\le m<e$. The $B$ cell sums have scaled masses $5-m,e-m,m$, and the $C$ sums have unrestricted masses, allowing zero. Use the [ordinary fan Gram matrix](UNIFORM.md) with both mark masses one, replacing its cell-size equations by just these $B$ masses and keeping the state equations at both marks. Pair (1) with every displayed vector. Ten of the twelve profiles give contradictions. For each of $(e,m)=(3,1),(4,2)$ two more tests exclude the negations of the two strict inequalities in (3). The product there is the product with the common $C$ cell since $z$ misses the private cell of $x$.

For the last test take $y,z\in W$ of degree four with disjoint $A$ lists $G,H$. Use
$$
\psi, f_x, f_y, f_z, F_U, F_G, F_H
$$
and eight $C$ sums grouped by membership in $V$ and by the four masks toward $y,z$. Every diagonal is the product with the state. The first seven scaled diagonals are $10,1,1,1,5,4,4$. Distinct groups of one context are orthogonal. The $x$ vector misses $y,z$ and all $C$ groups outside $V$. The $U$ sum misses $V$. The two marks $y,z$ miss the opposite lists $H,G$ respectively and all cells missing their own bit. The sums on $G,H$ are orthogonal to cells containing the corresponding bit by triangle freedom. Each mark has scaled product one with its own list sum. Pair (1) and the sum of all $C$ cells equaling $\psi$ with every vector. This proves the second local fact.

Finally, the degree bound and noncontainment leave just two degree-four rows with three common neighbors as a possible violation of the common-neighbor claim. Use the first two-mark test with $B$ cell masses $1,1,3$ after scaling and omit (1), which need not hold now. This gives another strict contradiction.

Run `python3 -B -S flat_five.py` to verify [all sixteen certificates](flat_five.json.gz). For the two-neighbor input see [the squared-norm proof](DOUBLETON.md).

# Contacts force orthogonal pairs between neighbourhoods

Take four real or complex orthonormal bases with no pairwise nonorthogonal transversal. Join vectors by an edge when they are nonorthogonal. Fix an edge $xy$, take either remaining basis $A$, and put
$$
q=9|\langle x,y\rangle|^2,\qquad
k=|N_A(x)\setminus N_A(y)|.
$$
The following strict bounds hold in every dimension. The same test applies with $x,y$ interchanged.

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Upper bound for $q$ | .075 | .313 | .585 | .786 | .947 | .9993 |

In particular $q=1$ requires seven exclusive contacts on each side. The two supports have at least four common contacts in that case, as shown below. Hence they each have size at least eleven and their union has size at least eighteen.

**Counting consequence.** Between any two other neighbourhood parts of a root $x$, there are at least 46 orthogonal pairs. If one part has ten or eleven rays the lower bound is 48 or 47 respectively. Indeed $k>4q/.786$ except for the possible limiting comparison at $k=4$, where strictness still holds. Summing over $y$ in the second part uses $\sum_y q=9$. For the last two bounds use $k>4+(q-.786)/.161$ instead. For $k\ge7$ use $q\le1$.

## Proof by two Gram matrices

The three neighbourhood parts $A,B,C$ of $x$ are orthonormal families, each spanning $x$, and there are no triangles among them. Here $y\in B$ and we now restrict each basis name to the corresponding part. For each event $v$ write $f_v=P_v x$ with $P_v$ the rank-one projector. The sum of $f_v$ over any part equals $x$. Write $Y=f_y$, $H$ for the sum over the $k$ marked events of $A$ orthogonal to $y$, and $U=\Pi_A Y$ for projection onto the span of $A$. Use real parts of Hermitian products throughout.

Partition $B$ into the singleton $y$ and groups $b_i$ by their number $i$ of marked neighbours. Partition $C$ into $c_i,d_i$ by this same count, using $c_i$ for neighbours of $y$ and $d_i$ otherwise. Every member of $c_i$ is orthogonal to every unmarked event of $A$ by triangle freedom, hence $i\ne0$. Indeed it has nonzero overlap with $x$ and $x$ is a sum over $A$. This also rules out $k=0$ since $y$ has a neighbour in $C$.

Take the first Gram matrix of $x,H,U$ and the group projections of $x,H,Y$ as listed in the checker. A group projection means projection onto the span of its members. The projection of $H$ into $c_i$ is the projection of $x$ there. The projections of $Y$ into $C$ vanish outside the $c_i$. The vector $U$ is orthogonal to $H$ and all $c_i$, and $(x,U)=\|Y\|^2$, $(Y,U)=\|U\|^2$. Distinct groups within one part are orthogonal. Opposite groups of counts adding to more than $k$ are orthogonal by triangle freedom. Pairing any vector with a group projection onto that group allows replacing the vector by its own projection. These rules and the state sums give the linear identities in the checker.

For the second Gram matrix, expand $H$ and each group projection into individual components. Give each component its exact set $S$ of marked neighbours, using a singleton index for each summand of $H$. Tensor each component with $\sqrt{k}(1_S-|S|\mathbf{1}/k)$ before summing. The squared norm of $H$ is multiplied by $k-1$, products of $H$ with group $i$ by $k-i$, and within-group products by $i(k-i)$. Products between opposite groups of counts $i,j$ are multiplied by $-ij$, since only disjoint masks can contribute. Zero vectors can be omitted.

Put $p=\|H\|^2$. The usual overlap bound gives $9p\le k$ and $q\le1$. For $T=2(\Pi_B+\Pi_C)-I$, triangle freedom makes $\Pi_B f_a$ and $\Pi_C f_a$ orthogonal for each marked event $a$, so $\|Tf_a\|^2=\|f_a\|^2$. Cauchy applied to the $k$ summands gives
$$
8(\Pi_B H,\Pi_C H)=\|TH\|^2-p\le(k-1)p.
$$
Now impose the contrary $q\ge$ the corresponding table entry. The [checker](exclusive.py) uses only integer arithmetic. In its function `model`, the variable `q` is the Born probability, so `9*q` represents the scaled $q$ in the table. Run `python3 -BS exclusive.py` with the accompanying certificate. Nonnegative combinations of these inequalities, arbitrary equality multiples, and traces against positive semidefinite integer Gram factors have strictly negative constant term even after adding the sum of absolute nonconstant coefficients. All free variables are entries of the first Gram matrix with absolute value at most one. This is a contradiction.

## Independent argument for the endpoint

Suppose $q=1$. In the neighbourhood of $x$, $y$ is rigid, meaning probability $1/9$. By the rigid-event identities in [Theorem 3.1](../../RESULTS.md#31-rigid-and-near-rigid-events), its neighbours in $A$ have total mass $1/3$. If there are only three they are all rigid. Any two would have $y$ as a common neighbour of mass $1/9$, contradicting the rigid pair identity of total mass $1/12$. Therefore at least four are shared.

The exclusive neighbours have total mass $2/3$. If there are at most six they are exactly six rigid events. Choose $b\in B$ by its Born probability and let $J$ count its neighbours among the six. The rigid identities give $\mathbb E J=2$ and $\mathbb E\binom J2=15/12$. Hence $\mathbb E[(J-2)(J-3)]=1/2$. This integer-valued polynomial is nonnegative on integers, whereas $b=y$ alone contributes $6/9$. This proves $k\ge7$ without computation.

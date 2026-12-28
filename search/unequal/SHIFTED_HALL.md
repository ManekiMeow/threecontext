# Strict expansion for unequal contexts

**Statement.** Consider any two positive contexts $A,B$ of a three-context GHZ realization in any dimension over the reals or complexes. Write $a=|A|$, $b=|B|$. If $S\subseteq A,T\subseteq B$ are nonempty with all overlaps on $S\times T$ zero, put $v=a-|S|$, $m=b-|T|$. Then

$$
v+m\ge11 \quad\text{or}\quad (v,m)\in\{(9,1),(1,9)\}.
$$

In particular, $a-v$ rows see at least $11-v$ columns for $2\le v\le8$. When the set of neighbors is the entire opposite context, this last bound holds since $b\ge9$. The statement survives adding allowed edges. It uses no earlier small-size exclusion or assumption that the realized event count is minimal.

For a source context of size 10, 11 or 12, the new bound applies to subsets of sizes 2 through 8, 3 through 9 or 4 through 10 respectively. The corresponding lower bounds on the number of neighbors are $s+1$, $s$ or $s-1$ for subset size $s$. In particular, **the strict bound from a ten-event context persists into arbitrary target sizes**. If the realization is minimal under deleting and merging events, the exceptional case $m=1,v=9$ requires $a=10$, since otherwise all of $S$ can be merged.

## Conventions and reductions

Use $f_i$ for the event vectors weighted so that each context sums to $\psi$, and $[x,y]=9\operatorname{Re}(x^*y)$, $|x|^2=[x,x]$. Thus $|\psi|^2=9$, $q_i=|f_i|^2=9p_i$. Write $P$ for the third context projection, $Q$ for the projection onto $B$ and $H$ for the projection onto $A$. All projections act on the original Hilbert space. For $i$ in $A$ put $T_i=Qf_i$, and in $B$ put $T_i=Hf_i$. Write $P_i=Pf_i$ and $V_i=2(P_i+T_i)-f_i$. Triangle freedom gives $[P_i,T_i]=0$ and $[P_i,P_j]=0$ for adjacent $i,j$ across the pair. Thus

$$
|V_i|^2=q_i,\qquad [V_i,\psi]=3q_i,\qquad q_i\le1.
$$

In particular $a,b\ge9$. Both $v,m$ are positive by the state sum. If $m=1$, replace all members of $S$ by their vector sum, a single event after normalization. The union of their third-context neighborhoods avoids the neighbors of the sole covering column. Hence the merged context still realizes a paradox and its merged event is a leaf. By the [leaf bound](../audit30/input/inputs.md) (B4, independent of sizes) $p\le1/25$ the remaining $v$ probabilities sum to at least $24/25$, forcing $v\ge9$. The other orientation is identical.

If $v,m\ge2$ and $v+m\le10$, shrink $S,T$ to reach $v+m=10$. Neither complement must exceed eight. Transpose if needed so $2\le m\le5$. Let $U=B\setminus T$ be the $m$ covering columns, $X=\sum_{i\in S} f_i$, $Y=\sum_{i\in U}f_i$, $d=|X|^2$, $u=|Y|^2$, $c=[PX,PY]$. Then $[X,Y]=d$, and

$$
 m-1=9-v\le d\le u\le m .
$$

## The middle sizes

The existing middle Hall estimate needs only the number of covering columns. For any real $h$ put $Z_j=V_j-(X+h\psi)/m$ on $U$. For $i\in S$ of degree $k_i$,
$$
\sum_{j\sim i}[Z_j,f_i]=(1-(1+h)k_i/m)q_i .
$$
Bessel on the individual column's adjacent rows, followed by Cauchy on each row, gives the lower bound below. The upper bound follows from $\sum_{j\in U}[V_j,X]=d+2c$ and $4c\ge(d+u)^2/9-(u-d)$ by polarization.
$$
\kappa d\le m\sum_{j\in U}|Z_j|^2
\le9h^2+(2h-2)d+(m+1-6h)u-(d+u)^2/9,\quad
\kappa=\min_{1\le k\le m}\frac{(m-(1+h)k)^2}{mk}. \tag{1}
$$
Applying this to $T$ and the covering columns $A\setminus S$ replaces $(m,d,u)$ by $(10-m,9-u,9-d)$ regardless of the total context sizes.

For $m=5$ take $h=1$. Then $\kappa=1/15$, forcing both $d+u<9$ and $18-d-u<9$. For $m=4$, use $h=3/4$ and the tangent to the last term at $d+u=27/4$. For the complementary six columns use $h=4/3$ and the tangent at $45/4$. Twice the first upper bound minus its charge, plus the complementary bound minus its charge, gives
$$
0\le29/16-9d/16-u/9\le-5/24
$$
since $d,u\ge3$. This part is the argument of note 32 with arbitrary row counts.

## The small covers

Suppose $m=2$ or $3$. There is an outside row $z\in A\setminus S$ meeting $U$. To see this, suppose otherwise. The sums over $S,U$ then coincide, since $[X,Y]=d=u$. The complementary sums also coincide. In either component take the side with exactly $k$ events, using $U$ on the first component and $A\setminus S$ on the second, so $k=m$ or $10-m$. For its sum $L$ of mass $r$ the opposite projection fixes $L$. Hence
$$
kr\ge\left|\sum V_i\right|^2=|L+2PL|^2=r+8|PL|^2\ge r+8r^2/9 .
$$
The positive masses in the two components sum to nine and their upper bounds $9(k-1)/8$ also sum to nine. Thus both attain equality. Every $V_i$ in that side equals $(L+2r\psi/9)/k$. On summing its brackets against any fixed opposite event in that component over adjacent $i$, the state equation gives the opposite event's mass. Therefore its degree is $k/(1+2r/9)=4k/(k+3)$. For $k=7,8$ this is nonintegral, a contradiction.

Label the $m$ columns from 0 to $m-1$. Either $z$ meets exactly column 0 after relabeling, or it meets at least columns 0 and 1, with no restriction on the others in the latter case. Group the rows in $S$ by their exact nonempty contact subset in $U$. Replace each group by its sum, allowing zero vectors for empty groups. Members of a group have identical column neighborhoods, so every third-context neighbor of any member is orthogonal to all the group's column neighbors. Consequently $[P_i,T_i]=0$ still holds for a group vector. All other projection, state and orthogonality identities used below hold as well.

The displayed rows are these $2^m-1$ group vectors in increasing binary-mask order, then $z$. The displayed columns are $U$. With $I$ the displayed row indices put $R=\psi-\sum_{i\in I} f_i$. It is a sum of $9-m$ **original** remaining rows. Applying Cauchy to the sum of their $V$ vectors gives
$$
W=8[PR,QR]-(8-m)|R|^2\le0.
$$
Indeed $|2(P+Q)R-R|^2=|R|^2+8[PR,QR]$. Expanding the residual gives
$$
W=m|\psi|^2-(8+m)\sum_{i\in I}q_i+8\sum_{i,j\in I}[P_i,T_j].
$$

### Four exact certificates

Let $G$ be the real Gram matrix of $\psi$ followed by $(f_i,P_i,T_i)$ for the displayed rows, then the displayed columns. The file [shifted_hall.json](shifted_hall.json) gives integers $s>0$ and weights $w_l$ for each of the four cases. Form $M$ by representing the following combination of Gram entries as a trace.
$$
\operatorname{tr}(MG)=2sW+2\sum_l w_l E_l .
$$
For each bracket $[u,v]$ with coefficient $2c$, add $c$ to both symmetric positions of $M$ (twice to the same entry on a diagonal). Every $E_l$ vanishes by one of the following rules.

* State pairings $[\psi,f_i]=[\psi,P_i]=[\psi,T_i]=q_i$, and $[P_i,T_i]=0$.
* Projection identities $[f_i,P_j]=[P_i,P_j]$, and $[f_i,T_j]=[T_i,T_j]$ on the same side or $[f_i,T_j]=[f_i,f_j]$ across sides.
* Distinct vectors on the same side are orthogonal. Each group vector has $q_i=\sum_{j\in U}[f_i,f_j]$ by confinement.
* A required edge gives $[P_i,P_j]=0$. A missing edge gives $[f_i,f_j]=0$. The optional edge for $z$ contributes no equation.

[verify_shifted_hall.py](verify_shifted_hall.py) specifies the order of the identities, reconstructs all four matrices and checks all 106 leading minors by fraction-free elimination. The two orders are 19 and 34. In every case $M$ is positive definite, so $\operatorname{tr}(MG)>0$ since $G$ is PSD with $G_{00}=9$. This contradicts $W\le0$ and proves the statement. The checker uses only the Python standard library.

```sh
python3 -B -S verify_shifted_hall.py
```

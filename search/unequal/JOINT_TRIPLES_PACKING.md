# Packing almost disjoint lists around a fixed edge

The [test](joint_triples_packing.py) uses triangle freedom, the
probability bound $p\le1/9$, a lower bound $k$ on all degrees from
$B$ to $C$, and **distinct** $C$-lists for the events of $A$.
Distinctness follows by merger in a smallest paradox, as in the
[profile filters](JOINT_INDEX.md). No restriction on the field
or dimension enters.

Write $X,Y,Z,I$ for the $C$-lists of $x,y,z\in A$ and $i\in B$.
Fix $h$ with $s=c-k-h\ge1$ and a degree cutoff $q$.
Use each edge $xi$ with $|X|=h$ and $|I|=k$ once.
Put $T=C\setminus(X\cup I)$ of size $s$. Mark the neighbors $y\ne x$
of $i$ in $A$ satisfying
$$
d_B(y)\le q,\qquad Y\setminus X=T,\qquad |Y\cap X|\le1.
$$
Thus $Y$ is $T$ or $T$ with one extra point from $X$.

**Linear count.** The marks can be counted from ordered $x,y$.
Require $|X|=h$, $d_B(y)\le q$, $|Y\setminus X|=s$ and $|X\cap Y|\le1$.
For any common $B$-neighbor $i$, the list $I$ lies in the $k$ points
outside $X\cup Y$, hence occupies all of them. Every such $i$ works
and $T=Y\setminus X$.

**Pair count.** A pair of marks $y,z$ on the same edge satisfies
$$
Y\cap Z=T,\qquad |Y\setminus Z|,|Z\setminus Y|\le1
$$
by distinctness of $Y,Z$. Charge the pair to the unordered $y,z$
and their common neighbor $i$. There is **at most one** charge
per $y,z,i$ since $X=C\setminus((Y\cap Z)\cup I)$ determines $x$.
This bounds the total charges above by counting all pairs $y,z$
of $B$-degrees $\le q$ with intersection size $s$ and both private
sizes $\le1$, once per common $B$-neighbor.

## Weighted inequalities

Write $D(V)=\sum_{v\in V}(10-90p_v)$ and
$R=C\setminus(Y\cup Z)$. Use the following contributions to
the edge total $E$, mark total $L$ and upper pair total $P$.

| Index | Edge $x,i$ | Mark $x,y,i$ | Upper pair $y,z,i$ |
|---|---|---|---|
| 0 | $D(\{i\})$ | $D(\{i\})$ | $D(\{i\})$ |
| 1 | $D(C\setminus T)$ | $D(C\setminus T)$ | $D(C\setminus(Y\cap Z))$ |
| 2 | $D(I)$ | $D(I)$ | $D(R)$ |
| 3 | $D(C\setminus T)$ | $D(C\setminus Y)$ | $D(R)$ |
| 4 | $D(X)$ | $D(X\setminus Y)$ | $D(R)$ |

In each row, for $j=1,2$,
$$
P+\binom{j+1}2 E-jL\ge0.
$$
For the first three use the number $n$ of marks on each edge and
multiply $(n-j)(n-j-1)/2\ge0$ by the edge weight. For row 2 use
$I\subseteq R$ on charged pairs. For rows 3 and 4 fix each
$v\in C\setminus T$ or $v\in X$, respectively, on that edge. Count
only marks with $v\notin Y$ for $n$, multiply by $D(\{v\})$ and
sum. A charged pair then contributes at most $D(R)$.

The edge total uses the pair average times $ab$, the mark total
times $a(a-1)$ and the upper pair total times $\binom a2$. The
factor for common $i$ is the shared $B$-count, or the shared
$B$-deficit in row 0. Complements use $D(C)=10(c-9)$.
All coefficients use existing variables.

Use `joint_triples_packing.apply(s)` for $c=10,k=3,h\in\{4,5\}$
and each available cutoff. Run `python3 -B -S control_triples_packing.py`
for direct recounts including the charged pairs on H33 and the formal
[$(10,10,11)$ control](review_joint.py). H33 uses the actual minimum
$B$-to-$C$ degree. Its split versions can have identical lists, so
those are omitted.

# An antichain left by five common neighbors

**Result.** In two tens $A,B$, if $x,y\in A$ have five common neighbors in $B$, then
$$
p_x+p_y<109/711.
$$
This strengthens the [arbitrary target bound](UNIQUE_COMMON.md) when $|B|=10$. No assumption on the third size, dimension or maximality is required. The argument works in any triangle-free extension and over either field.

Consequently $x,y$ consume more than $3/5$ of the unit deficit. The other eight rows in $A$ have combined deficit less than $30/79<2/5$. They form an antichain towards each other context by [the chain bound](CHAIN.md), and each has probability above $1/15$, ruling out leaves among them. At most two of those eight can have any direction of degree two by [the simplex bound](SIMPLEX.md).

**At most one far pair among the other eight.** Write $\delta_i=1-9p_i$. A far pair, sharing no neighbors on either side, costs at least $1/5$ in total deficit by [Proposition 3.93a](../../exclusions/21-far-pairs.md). Thus two disjoint far pairs are impossible among the eight. If two far pairs share an endpoint of probability $c$, let $u$ be the sum of the two outer deficits. The same far mass inequality gives $u\ge2c$ and $1-9c\ge(2-u)/9$. Thus the three deficits sum to at least
$$
1-9c+\max(2c,81c-7)\ge30/79,
$$
where the minimum occurs at $c=7/79$. This also contradicts the deficit available.

## Partition by the two rows

Group $A$ into $x,y$ and the remaining eight. Group each of $B,C$ into four cells by exact adjacency to $x,y$, with binary masks $3,1,2,0$ for both, first only, second only and neither. The counts in $B$ are $5,a,b,5-a-b$, with $a\ge b$ after exchanging the two marked events. We have $a\le4$, since no event sees all of an opposite context. Omit empty cells of $B$. The sizes of cells in $C$ are unused.

**The private counts limit far pairs.** Write $h_x,h_y$ for the numbers of far partners. By the [one-sided degree bound](FAR_GROUPS.md),
$$
h_x\le (3-a)_+,\qquad h_y\le (3-b)_+.
$$
When $a,b\le2$, equality cannot hold on both sides. It would give positive far degrees at both rows, so the equality case of that bound would imply $p_x,p_y<1/18$, impossible by the cap on the other eight. Consequently for $a,b\le2$ there are at most $6-a-b$ far pairs in the ten, including the possible pair among the other eight. With two private neighbors each there are at most two far pairs.

## Projection test

For each group $i$ let $f_i$ be its sum of weighted event vectors, $p_i=\|f_i\|^2$ and $R_i$ the orthogonal projection onto the span of its event vectors. For groups of different contexts allow contact except where a marked row is absent from the other mask or the masks in $B,C$ intersect. Forbidden contacts mean the entire spans are orthogonal.

Use the real Gram matrix of columns $(i,i)=f_i$ and $(i,g)=R_g f_i$ for all ordered allowed contacts. As in earlier tests take real parts only after projection. Use the following identities.

* The masses sum to one per context and obey $0\le9p_i\le n_i$ when the size $n_i$ is used.
* Columns in orthogonal spans pair to zero. On rows in the span of $g$, column $(i,g)$ agrees with $f_i$. The sum of $(i,g)$ over any one other context for $i$ is $f_g$ by the state equation.
* For singleton $i$, projections of $f_i$ to different target groups are orthogonal, even in opposite contexts by triangle freedom.

Apply $8(Pv,Qv)\le(n-1)\|v\|^2$ from the [group argument](UNIQUE_COMMON.md) to unions of two or more groups within $A$ or within $B$, where $v$ is their sum, $n$ their size, and $P,Q$ are the full opposite projections.

## A matrix form of the group bound

For each group $i$ in $A,B$ with $n_i>1$, let $V_i$ be the list $f_i,(R_g f_i)_g$ over allowed targets. For each normalized event $e$ in the group, let $V(e)$ be the same list with $e$ in place of $f_i$. Entrywise Cauchy applied after taking any fixed real linear combination of the columns gives
$$
p_i\sum_{e\in i}\operatorname{Gram}(V(e))-\operatorname{Gram}(V_i)\succeq0.
$$
Indeed $f_i$ is a linear combination of the events with coefficient vector of squared norm $p_i$. The first matrix on the left has top entry $n_i p_i$. Its other diagonal entries equal the corresponding first-row entries
$\tau_g=p_i\sum_{e\in i}\|R_g e\|^2$. All remaining entries vanish by the singleton orthogonality identity.

[The checker](pair_five.py) assumes $711(p_x+p_y)\ge109$. Each of the eleven choices of private counts has a strict [integer contradiction](pair_five.json.gz) verified by the [residual rule](MODEL.md). Use coordinate bound ten, since the free $\tau_g$ are at most $n_i\le8$ and every Gram entry has modulus at most one. Run `python3 -B -S pair_five.py`.

# The cost of common neighbors

Fix $k$ events in a positive ten $A$. Suppose at most $t$ members of $B$ miss one or more of these events. Their **total deficit in $A$**, $k-9p$ with $p$ the mass of the selected events, is strictly greater than the corresponding entry. Blank entries are impossible by [the common list bounds](COMMON.md). No size condition on $B,C$, symmetry or maximality is needed.

| $k$ | $t=5$ | $t=6$ | $t=7$ | $t=8$ |
|---:|---:|---:|---:|---:|
|2|$14/25$|$29/100$|$1/10$|$1/250$|
|3||$3/5$|$21/100$|$1/100$|
|4|||$21/50$|$1/20$|
|5||||$21/100$|
|6||||$11/30$|

For example, any two pairs with at most five exceptions must intersect, even if they refer to different target contexts. A triple with at most six exceptions also has to intersect each quadruple with at most seven exceptions. These conclusions follow by adding deficits, which sum to one on the ten. For a fixed target there is [at most one pair with five exceptions](UNIQUE_COMMON.md).

## Two Gram matrices

Write $H$ for the sum of the $k$ marked weighted vectors in $A$, $K$ for the sum of their common $B$ neighbors, $V=\Pi_A K$, $Z=\Pi_C K$ for its projections and $q=\|K\|^2$. For $1\le i\le k$, let $B_i,C_i$ denote the projections of $H$ to the spans of events with exactly $i$ marked neighbors in the corresponding context.

Take the real Gram matrix of
$$
\psi,H,K,V,Z,B_1,\ldots,B_{k-1},C_1,\ldots,C_k.
$$
Here and below take real parts after all projections. The state products of $H,K,V,Z$ are $p,q,q,q$. Pairing $K$ with $V,Z$ gives their squared norms, and $(H,V)=(H,K)$. Similarly $H$ pairs with each $B_i,C_j$ to its squared norm. Different contact counts within a context give orthogonal projections. $K$ is orthogonal to the listed $B_i$. Triangle freedom gives $K,Z$ orthogonal to all $C_j$, $H$ orthogonal to $Z$ and $B_i$ orthogonal to $C_j$ whenever $i+j>k$. The state products of the listed $B_i$ sum to $p-(H,K)$ since $K$ is the projection of the state onto the common span. Those of the $C_j$ sum to $p$.

For a second Gram matrix, expand $H$ and every $B_i,C_j$ into individual event components. Label a summand of $H$ by its singleton index and an opposite summand by its exact set $S$ of marked neighbors. Tensor each summand with
$$
\sqrt{k}\,(1_S-|S|\mathbf{1}/k)
$$
before adding. The new vectors for count $k$ vanish. The diagonal of $H$ is multiplied by $k-1$ and the diagonals for count $i$ by $i(k-i)$, since each sum has orthogonal components. Products of $H$ with a count $i$ acquire the factor $k-i$, since the singleton must belong to $S$ for a nonzero product. Mixed products between counts $i,j$ in opposite contexts acquire the factor $-ij$, since only disjoint labels can contribute.

## Complement inequalities

Apply the complement inequality in [COMMON.md](COMMON.md) to $H$ and $K$. With $B_k$ orthogonal to every $C_j$, we obtain
$$
8\sum_{i<k,\,j\le k}(B_i,C_j)\le 1-k+(7+k)p,
\qquad
8(V,Z)\le t-9+(17-t)q .
$$
Here both indices start at one. Using an upper bound $t$ on the complement size is valid because $q\le1$.

For each entry $u/v$ add the contrary inequality $9vp\ge kv-u$. [The checker](common_mass.py) verifies the [eleven integer certificates](common_mass.json.gz) by the [residual rule](MODEL.md). All variables are entries of the first Gram matrix and have modulus at most one. Run `python3 -B -S common_mass.py`.

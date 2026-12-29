# Two versus three common neighbors between the tens

Allow arbitrary positive probabilities, dimension and field for $(10,10,11)$. Assume that **between the two tens** the degrees are at most four in both directions. No degree assumption involves the eleven. Work in a triangle-free extension.

Across the two tens combined, let $N_j$ be the number of unordered pairs in a ten with exactly $j$ neighbors in common in the opposite ten. Let $L_j$ count those pairs among them with at least one endpoint of degree three towards that ten. Then
$$
3N_2\ge N_3,\qquad N_2+L_2\ge 3L_3.
$$
Only $j=2,3$ contribute to four-cycles. A pair with four common neighbors would have identical lists. Such a pair could merge into a single event giving a nine opposite a ten, [impossible](../audit30/input/inputs.md).

## Proof

Use the bipartite graph whose vertices are unordered pairs from one ten or the other and whose edges are four-cycles between the tens. A vertex contributing to $N_2$ has degree one, a vertex contributing to $N_3$ has degree three. Call the latter *full* if all three of its neighbors also have degree three.

Fix a degree-three vertex $\{i,j\}$, whose common list is $U$ of size three. Each neighbor is a pair from $U$. If that neighbor has degree three, its common list is $\{i,j,k\}$ for some other row $k$. By [the complete three-by-three exclusion](THREE_BY_THREE.md), $k$ sees exactly two members of $U$, and distinct neighbors give distinct such rows.

If the neighbor is full, $k$ has three common entries with $i$ and also with $j$. Thus $i,j$ must each have one private entry, and $k$ must see both. Consequently its entire list lies in the same union of five entries. Three full neighbors would confine five rows to five entries, contradicting [strict expansion](SHIFTED_HALL.md). So every degree-three vertex has at most two full neighbors. If there are $f$ full vertices, counting incidences with them gives $3f\le2N_3$. Each of the remaining $N_3-f$ vertices has at least one neighbor of degree one, all distinct. This proves the first inequality.

For the second, start from each pair counted in $L_3$, writing $i$ for its degree-three endpoint. This is a one-step inclusion. There is [at most one per ten](ONE_STEP.md). For each of its three neighbors in the graph, charge that neighbor if it has degree one. Otherwise, using $k$ as above, charge $\{i,k\}$ in $L_2$, since $i$ sees exactly $U$. Charges of the first kind are distinct by degree one. Charges of the second kind are distinct by uniqueness in each ten and distinctness of the rows $k$. Counting the two kinds separately proves the claim.

## Implementation

Use [joint_squares.apply(s)](joint_squares.py) with the joint model. These two inequalities use only the ordinary marked-pair frequencies. The optional argument `selected=True` additionally assumes all six directions have degrees three or four, maximality, and the [six integer checks](joint_cert.py). It then adds [the bound of two](JOINT_CYCLES.md#at-most-two-selected-pairs-in-the-two-tens-combined) for the subset of $N_3$ whose pairs also have three common neighbors in the eleven.

Under the stronger hypothesis of degrees three and four throughout a maximal extension, [the full inequality](JOINT_SQUARES_FULL.md) is $N_2\ge N_3$. Use `full=True` after verification of the upper bound on edges between the tens.

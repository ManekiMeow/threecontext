# A determinant threshold at 289 and the absence of four-by-four zero rectangles

**Theorem.** For any binary matrix $X$ of order ten, if $D=|\det X|\ge289$, the Hamming distance between distinct rows, or between distinct columns, lies in $[4,7]$. This includes the distances to an extra zero row or column.

Applied to $X=J-H$ at [46 contacts](TT_CENTERED46.md), this forces degrees three to six and pair distances four to seven whenever at least two of the twenty mutual degrees are three. In fact **no four-by-four all-zero submatrix of $H$ can occur at 46 contacts**, regardless of the degrees. Hence every event of the third context has at most three neighbors in at least one ten. There are no assumptions on the third size, weights, field or dimension.

## Constraining a Gram matrix with a fixed pair

Border $J-2X$ by ones. Its absolute determinant is $1024D$. By [the change of border](TT_CENTERED_SPLIT.md#changing-the-border), every row pair has distance three through eight. Negate rows as necessary so their negative counts are even. The Gram has diagonal eleven, and the entry for distance $d$ is $(-1)^d(11-2d)$. Thus the allowed entries are $-5,-1,3$, and we must rule out $-5$. Use the same argument on columns.

In the larger class of all positive definite matrices with these entries, prescribe a single pair with entry $-5$. Write $U=1024^2$. The following comparisons use [the duplication argument and block notation](ORDER_ELEVEN.md#duplicating-rows-outside-a-fixed-principal-submatrix).

| Order | Threshold for the determinant | Maximum at or above threshold |
|---|---:|---:|
| 9 | $968U$ | $968U$ |
| 11 | $289^2 U$ | $86016U$ |

In order eleven, among the block matrices in the calculation **none at or above threshold has square determinant**. We justify below why the block test also suffices for this square claim in the sign problem.

At a maximum at least as large as the threshold, any two free indices (outside the prescribed pair) have larger Schur diagonal $b>8$ after conditioning on the other indices. Otherwise the determinant is at most $64M_7$ in order nine and at most $64\cdot968U$ in order eleven, both too small. Thus duplication makes all free indices split into blocks, with common links to the fixed pair in each block.

For a partition $p$ of the free indices write $B=B(p)$, and let $z,z'$ be the two strings of links from the fixed pair to the blocks. Use $W$ from the linked proof, with $x=W(z,z)$, $y=W(z',z')$. Then
$$
\det G=B\big[(11-x)(11-y)-(5+W(z,z'))^2\big].
$$
The bracket is at most $36$ if $\sqrt{xy}\ge5$, insufficient in every partition. Otherwise it is at most $96-6(x+y)$ by Cauchy. As there, $x,y\ge\ell=\max(0,4t-1)$. If a link in $z$ is $-5$, the completed-square estimate gives $x\ge4t-1+8/3$, since $z_i^2-2z_i-3=32$ and each block weight is at least $1/12$. The same holds for $z'$. The checker compares these bounds with the thresholds, leaving only $-1,3$ links, and compares the surviving pairs of strings exactly. This proves the table. The attained maxima have positive Schur diagonals as checked directly.

## A quantitative duplication step

Now work in the **actual** order-eleven Gram, which might not maximize the determinant. Suppose it contains a fixed $-5$ and has determinant at least $289^2 U$. For any two free indices with mutual entry different from $-1$, condition on the other nine. Write $R$ for the conditioning matrix, $f,g$ for the two link columns and $a\le b,c$ for the two Schur diagonals and the Schur off-diagonal respectively. Put $r=(a+b)/2$. The order-nine bound gives
$$
r^2\ge ab-c^2\ge289^2/968,\qquad r>9.28.
$$

If the mutual entry is $-5$, then $|c|\ge r-6$ by Cauchy. If it is three and $f\ne g$, then
$$
c=r-8+\tfrac12(f-g)^\top R^{-1}(f-g)\ge r-8+\frac{32}{43}.
$$
Indeed, two unequal coordinates give squared length at least $32$ on that pair and the corresponding principal matrix has norm at most sixteen. This gives inverse quadratic form at least two by restricting the variational formula to those coordinates. For a single differing coordinate its squared difference is at least sixteen. Its diagonal in $R^{-1}$ is at least $1/(11-1/4)$. To see this, condition that index on the other eight. If a link has magnitude at least three, its diagonal loss is at least $9/11$. Otherwise all eight links are $-1$ and the loss is at least $8/(11+7\cdot3)=1/4$ by testing the all-ones vector.

In either situation duplicate the second free index onto the first as in the original proof. The result $G'$ is positive definite with the same prescribed $-5$, so the table applies. Now
$$
\det G \le \det G'\frac{r^2-(r-8+32/43)^2}{16r-64}
< 289^2 U.
$$
The fraction decreases with $r$ and the strict comparison already holds at $9.28$ with $\det G'=86016U$. This contradiction forces every free pair with entry other than $-1$ to have entry three and identical links to the rest. Hence the actual Gram itself has the tested block form. Its determinant must be a square, contradicting the test.

Run **python3 -B -S tt_distance.py** for the [rational comparisons and link checks](tt_distance.py). There are 50 pairs of link strings reaching the order-eleven threshold, counting unordered pairs with blocks in the checker's fixed order.

## Small rectangles from individual third events

Suppose now that $H$ has 46 contacts. Every all-zero rectangle of $H$ with sides $a,b\ge2$ satisfies
$$
\boxed{a+b\le7.}
$$
In particular its area is at most twelve. Here are the three minimal obstructions up to transposition. Recall that degrees are at least three, and distances at least three. If two mutual degrees are three, the [46-contact determinant floor](TT_CENTERED46.md) is 295, so the distance bound improves to four by the theorem.

* **Two by six.** The two rows have at least three contacts each within the same four columns, giving distance at most two.
* **Three by five.** On five remaining columns at most one row can have four or more contacts. Thus at least two rows have degree three, so distances are at least four. A degree four or five is then impossible against either triple. The three triples would need pairwise disjoint two-element complements in the five positions.
* **Four by four.** In each orientation the four rows have their contacts in the six remaining columns. At degree six the other three rows would all have degree three by the distance bound. This forces distances of at least four, impossible against the six. If all four degrees were four or five, the four omitted sets within the six positions would have sizes one or two. They would be disjoint by distance at least three, with at most one singleton. This needs at least seven places. Thus each orientation contributes a degree three. Distances are now at least four. Choose the orientation with at most two degrees of three among the four rows, possible since at most four occur in total. The two or more remaining rows must all have degree four, since the omitted singleton of a five cannot have distance four from a set of size one or two. Their omitted pairs must be disjoint. The omitted triple of a degree-three row must avoid both pairs by the same distance bound. This requires at least seven places again.

If just one side of a nonempty zero rectangle has size one, the other is at most seven by the degree floor. Thus the area bound holds in all cases. For a third event take its two neighbor lists as the sides. Triangle freedom makes the rectangle zero even in an extension.


At $D\ge289$ there is an extra restriction on a three-by-four zero rectangle. On the other six positions, the three rows contribute at most two to the sum of their three pair distances per position. Since each distance is at least four, all distances are four and every free position sees one or two of the rows. Hence the degrees have the same parity and sum at most twelve. The only possible triples are $444,333,335$ up to order.

[Counting the links of the bordered Gram](TT_STAR.md) couples this distance threshold to a restriction on degree six in the 31-event problem.

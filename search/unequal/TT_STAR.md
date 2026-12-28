# A degree six at 46 contacts forces a low event above determinant 288

**Theorem.** Suppose a positive $(10,10,11)$ realization over either field in any dimension has a maximal triangle-free extension with 46 contacts between the tens. If $D=|\det(J-H)|\ge289$ and all six directional degrees are at least three, then **every degree between the tens is at most five**. The determinant hypothesis holds automatically if at least two of the twenty mutual degrees are three.

The argument gives a local statement. At $D\ge289$, if a row of $H$ has degree six, then it has at most two neighbors in the eleven or at least one such neighbor has degree at most two into one of the tens. Here $H$ is the ten-by-ten contact matrix of the extension in either orientation.

## Number of links at a Gram index

Use the order-eleven Gram of [the distance theorem](TT_DISTANCE.md). Its off-diagonal entries are $-1,3$ since $D\ge289$. Call a pair with entry three a link. Equivalently its original distance was four or seven, counting the border row as the zero row of $J-H$.

* If $D\ge289$, every index has at most six links.
* If $D\ge304$, every index has at most five.

Fix the first index and all its links, say $j$ in number. Maximize the determinant over positive definite Grams with the same entries allowed, preserving this first row and column. By the [duplication lemma](ORDER_ELEVEN.md), for two indices having the same entry towards the first, the larger Schur diagonal must be greater than eight at any maximum reaching the threshold. Indeed $64M_9=(288\cdot1024)^2$. Duplicating such an index onto the other preserves the specified first row. Therefore the $j$ linked indices and the $10-j$ unlinked indices each split into blocks with entry three inside and minus one across distinct blocks on that side. The links between the two sides are constant on every block pair.

Write $p,q$ for the partitions, $B(p),B(q)$ for the block determinants and $t,u$ for their sums of block weights in that lemma. The determinants obtained on each side by adjoining the first index are
$$
X=B(p)(11-9t/(1-t)),\qquad Y=B(q)(11-u/(1-u)).
$$
Use the minimum of $XB(q),YB(p),XY/11$ as an upper bound by the block determinant inequality, conditioning on the first index in the last form. At $j\ge8$ this suffices. For surviving partitions, the rectangular matrix of links between blocks may be put in lexicographically least order under permutations of equal-sized blocks. Hence equal-sized blocks have sorted strings in both orientations.

Run **python3 -B -S tt_star.py** for the [integer checks](tt_star.py). At $j=7$ only 60 link arrays require determinants, at $j=6$ only 781 for the higher threshold. Compute the determinant on block-constant vectors by summing entries into each block, and multiply by eight for each omitted direction. The quotient is diagonally similar to the symmetric matrix in the normalized block basis, so a nonpositive leading pivot excludes positive definiteness. The respective upper bounds divided by $1024^2$ are $76032<289^2$ and $88128<304^2$ on the tested arrays.

## The four columns missed by a six

Let $r$ be the row of degree six. Write $L$ for its four missed columns. By the distance theorem every other row touches at least one of $L$, since a subset of the six contacts has distance at most three from $r$. No other row touches all four, since that would give distance at least eight at degree at most six.

Suppose $r$ sees at least three members of the eleven and each of them sees at least three events in each ten. Each such event sees exactly three columns of $L$. It cannot see all four since its other row neighbors would miss all four. These triples are distinct by [merger minimality](MODEL.md#coverage). Each triple supplies at least two further rows missing it. These rows cannot be reused across two triples since their union would be $L$.

We have found six rows touching just one column of $L$. Each has degree $k$ at most four, since its distance to $r$ is $8-k$. Write $a,b$ for the numbers of rows of degrees three and six in this ten. Counting to 46 shows that the number of degree-four rows is $4-2a+b$. Thus
$$
6\le4-a+b,\qquad b\le3
$$
by the [large-row bound](MIXED_HIGH_SIX.md). In particular $a\le1$. The row $r$ links to the border and to every degree-four row among the selected six. The six-link bound forces $a=1$, hence $b=3$. The five degree-four rows and the single degree-three row are exactly the selected six. The three other rows apart from $r$ have degrees six, six and five.

Now $r$ already has six links. The degree-five row cannot touch three columns of $L$, since its distance to $r$ would be seven. Thus the four columns of $L$ have degree sum at most $6+3+3+2=14$. At least two have degree three. Counting the degree-three row too gives at least three mutual degrees of three, so the [determinant floor](TT_CENTERED46.md) is 304. This contradicts the five-link bound.

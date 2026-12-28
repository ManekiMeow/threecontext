# At most one inclusion differing by a single neighbor

Let $A$ be a positive ten in a three-context GHZ realization and let $B,C$ be the opposite contexts. The other context sizes, probabilities and dimension are arbitrary. Both fields are allowed.

**For any triangle-free extension**, fix one target, say $B$. At most one unordered pair in $A$ has comparable $B$-neighborhoods whose sizes differ by at most one. This includes equal lists. Hence if all degrees from $A$ to $B$ are three or four, among the ten rows there are nine pairwise incomparable lists and at most one inclusion among all ten.

**In a maximal triangle-free extension**, the same uniqueness holds across the two targets combined. For a strict inclusion differing by one neighbor on at least one side the two rows have mass below $4/25$. If it differs by one on both sides, the mass is below $73/500$ and there is no other comparable pair in $A$, regardless of the other degrees.

In particular, suppose a maximal extension for $(10,10,11)$ has all degrees in $\{3,4\}$. In each ten, the only possible inclusion is between one row of type $(3,4)$ and one of type $(4,3)$, listing the other ten first. Such a pair consumes more than $343/500$ of the unit deficit. Among the eight remaining rows at most one pair has no common neighbor on either side by [the far-pair argument](PAIR_FIVE.md), since their total deficit is less than $157/500<30/79$.

## Arranging the two orders

For the fixed-target assertion, keep all $B$ lists unchanged. Replace the $C$ list of each row by the union of the $C$ lists of all rows with a containing $B$ list, including itself. No triangle arises since those $C$ lists all avoid its $B$ neighbors. Now every $B$ inclusion gives the reverse $C$ inclusion. In a maximal extension the same implication holds in both directions already.

Equal $B$ lists allow merging the two corresponding weighted vectors by addition, since no $C$ neighbor of either can meet the common $B$ list. The resulting nine have mass $1/9$ each by the probability cap. No inclusion between two of the nine on the fixed side is possible by [the chain bound](CHAIN.md), since $2/9>8/45$. This rules out any further comparable pair, including another touching the merged rows. In the maximal case the two lists on the other side were equal as well.

Suppose now that all relevant inclusions are strict. If two rows have a single private neighbor on the larger side, their combined probability is below $4/25$ by the first certificate below. Two disjoint pairs like this would cost more than $2(2-9\cdot4/25)>1$ in deficit. If both sides have one private neighbor, the stronger bound $73/500$ costs more than $343/500$ and even one disjoint comparable pair would cost more than $2/5$ by the chain bound.

## Three rows sharing inclusions

Use binary masks for three rows $x,y,z$ with bits $1,2,4$, respectively. A mask records exactly the rows adjacent to an opposite event. The following cases cover two inclusions sharing a row.

* **Chain.** Order the rows by increasing $B$ list with decreasing $C$ list. The only possible nonzero masks are $4,6,7$ in $B$ and $1,3,7$ in $C$. If either adjacent inclusion has a difference of one in either context, one of these four difference masks occurs once. By reversing the row order and exchanging $B,C$ if needed, take either mask $6$ in $B$ or mask $1$ in $C$ to occur once. Both tests give contradictions. A strict chain cannot have a difference of one between its two ends.
* **Two larger lists.** Take $x$ with its $B$ list contained in the incomparable lists of $y,z$. The possible nonzero masks are $2,4,6,7$ in $B$ and $1,3,5,7$ in $C$. If both differences in $B$ equal one, masks $2,4$ occur once each and $6$ is absent. Indeed each larger list must add a different neighbor. This test permits all four indicated $C$ masks.
* **Two smaller lists.** If the common row has the larger list on the fixed side, exchange the contexts so that the fixed side is now $C$. Then the $B$ list of $x$ lies in both other lists, while the two $C$ lists each omit one different member of the $C$ list of $x$. Masks $3,5$ in $C$ occur once each and $1$ is absent. All four indicated $B$ masks are allowed. The previous case and this one give contradictions without imposing strictness on the opposite side.
* **Maximal case.** With the same labeling as for two larger lists, the $y,z$ lists are incomparable in both contexts. If one inclusion differs by one in $B$ and the other by one in $C$, label $y$ as the row adding one in $B$. Then mask $2$ occurs once in $B$ and $6$ is absent. Mask $1$ is absent in $C$ because the one omission by $z$ must belong to $y$ by incomparability. The last test gives a contradiction. Exactly the same argument applies when the pair $x,y$ differs by one on both sides, even if the second inclusion has no single difference. Exchange $B,C$ first if needed so that $x$ is the smaller list in $B$.

## Integer checks

[one_step.py](one_step.py) verifies [seven integer certificates](one_step.json.gz). For the first two use just two rows with masks $1,2$. On one side mask $1$ occurs once and $2$ is absent. On the other side $1$ is absent and $2$ is unrestricted in the first test or occurs once in the second. Assume the mass of the pair reaches the claimed bound. The other five tests impose only the three-row mask conditions above. In all tests mask zero and any permitted mask of unspecified count can have arbitrary size, including zero.

Use [the partition and matrix inequalities](PAIR_FIVE.md) with the two or three marked rows, the rest of the ten as one group, and each allowed mask as a group in each other context. Apply the mass caps, the extra matrix inequality and the group-union inequalities only where the relevant sizes are specified. The only free entries besides Gram coordinates are trace terms for the unmarked group in the ten, bounded by eight. The [integer residual test](MODEL.md) therefore uses coordinate bound ten. Run `python3 -B -S one_step.py`.

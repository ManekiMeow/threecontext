# Four-cycles involving pairs with three common neighbors in each direction

Assume a maximal triangle-free extension at $(10,10,11)$ with degrees three and four throughout. Write $A,B$ for the tens and $C$ for the eleven. Use the [five checked bounds](JOINT.md#at-most-three-double-fours-in-the-two-tens-combined), in particular $a\le3$ for the total number of double fours in $A,B$ and at most one double four in $C$.

Call a pair of rows in one context **selected** if they share three neighbors in each of the two opposite contexts. Let $G$ count these unordered pairs in the two tens combined, $I$ the number of them involving a degree three, and $J$ the count of selected pairs in $C$. Let $S$ count four-cycles between the tens and $2H$ count four-cycles in the other two bipartite graphs combined. Then
$$
3S\ge 7G,\qquad S\ge 3G-\min(2,1+a/3,2I),\qquad 2H\ge G+6J.
$$

## Proof

Identical lists would permit merger, and in a maximal extension a strict inclusion reverses on the other side. Thus the types of a selected pair are either $34,43$ or $44,44$. In a ten the first kind occurs at most once by [the one-step theorem](ONE_STEP.md). Its endpoints cannot participate in the second kind. In the eleven only the first kind occurs.

Each selected pair in a ten belongs to exactly three four-cycles between the tens. Let $r$ count the cycles in which the opposing pair is also selected. Thus $S\ge3G-r$. Since $a\le3$, one ten, say $B$, has at most one double four. Its only possible selected pair is of the first kind. If present, its three common $A$ neighbors give three possible opposing pairs, so $r$ counts the selected pairs among those three. In particular $r>0$ needs $I\ge1$ and $G\ge2$.

If $r\ge2$, those opposing pairs share an endpoint, so they must both have types $44,44$. Thus $a=3$ and $G\ge3$. If $r=3$ the three events in $A$ are pairwise related by one exchange on each list. By the [three-row exchange result](ONE_STEP.md#incomparable-lists-differing-by-one-exchange) their $B$ lists have a common core of three members. These include the selected $B$ pair. One of this pair has degree three into $A$, so its list consists exactly of our three events. The other two members of the core each see those three. Neither can have an identical list. Both then extend it by one member, contradicting one-step uniqueness in $B$.

Hence $r\le2$. The cases $r=0,1,2$ give $3r\le2G$ and $r\le\min(2,1+a/3,2I)$. This proves both inequalities for $S$.

Finally each selected pair in the eleven accounts for three four-cycles towards each ten. A selected pair in a ten has three shared neighbors in the eleven. At most two of their three pairs are selected since every such pair joins unlike types $34$ and $43$. Thus at least one of the three cycles from each selected pair in a ten was absent from the $6J$ count. Those cycles are distinct, proving the last claim.

## Implementation

Use [joint_cycles.apply(s)](joint_cycles.py) after the [range constraints](joint_range.py). For a source with size $n$, multiply the probability of a selected pair by $\binom n2$. For the number of cycles multiply the expectation of $\binom m2$ by the same factor, where $m$ is the common count towards the target. For $G,I$ multiply again by two since the order starting with the two tens gives the mean over both choices. The two orientations of the order starting with the eleven give the same $J$ and average the two cycle counts to $H$. Finally multiply $3-a\ge0$ by the class counts, scaled class masses and $a$ itself. Those products use the scalar population Gram. These additional rows require no new variables.

## At most two selected pairs in the two tens combined

In the same degree regime **$G\le2$**. Start with the system for the [double-four bound](JOINT.md#at-most-three-double-fours-in-the-two-tens-combined), including its conclusion. Add the weighted neighborhood rows, the neighborhood projection test with the quotient, the second frame inequality, the centered neighborhood tests and the preceding four-cycle inequalities. The assumption $G\ge3$ gives an integer contradiction by [this certificate](joint_cycles3.json.gz). Run `python3 -B -S joint_cert.py` to check all six results in dependency order. For the last check the weighted sum is nonnegative, yet at most
$$
-256453475272439018651821+26603838244037952087270<0.
$$
Only the integer combination matters. The numerical optimizer reported a numerical error while producing the preliminary multipliers.

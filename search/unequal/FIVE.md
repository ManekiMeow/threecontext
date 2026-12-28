# Five neighbors cost a small probability

**Result.** In any real or complex three-context GHZ realization, let $c$ be an event in $C$ of probability $w$. Suppose the probabilities in $A$, and those of all $B$-neighbors of $c$, are at least $L$ for some $.097\le L\le .1$. If
$$
3w+7L\ge .942,\qquad 11w+50L\ge 5.86,
$$
then $c$ has at most four neighbors in $A$. This works on positive support or any triangle-free extension. No maximality or dimension assumption is needed. There is no condition on the other probabilities in $C$, nor on $B$ outside the indicated list. All decimals below are exact.

In particular this holds in $(10,10,11)$ throughout relative error $7/300$ of each context mean, taking $L=(1-7/300)/10$ and $w\ge(1-7/300)/11$. It also holds with $L=.099$ and $w\ge 1/12$, covering uniform $(10,10,12)$. The larger interval here applies to this degree restriction alone.

## Inequalities valid at arbitrary probabilities

Write $b_1,\ldots,b_k$ for all $B$-neighbors of $c$, and suppose for now that $k=2$ or $3$. Group $A$ and $C\setminus\{c\}$ separately by the exact subsets of marks $b_i$ to which each event is adjacent. Let $A_M,C_M$ be sums of weighted event vectors $f_i$ of the corresponding cells, indexed by nonempty masks $M\subseteq\{1,\ldots,k\}$. A cell with no events has sum zero. Write $a_M=\|A_M\|^2$, abbreviating masks by strings of indices, for example $a_{12}$ for the mass of precisely those events in $A$ meeting marks 1 and 2 only. Put
$$
q=1-\sum_{M\ne\emptyset} a_M,\qquad u_i=p_{b_i},\qquad U=\sum_i u_i,\qquad w=p_c.
$$
Thus $q$ is the mass of $A$ outside the union of the marks' neighborhoods. In particular $q\ge\sum_{a\in N_A(c)}p_a$ by triangle freedom.

The following five inequalities use no bounds on the probabilities. In each row impose only its indicated $k$ and empty cells.

| $k$ | Empty $A$ cells | Expression | Strict upper bound |
|---:|---|---|---:|
| 2 | none required | $15w+12U+a_{12}+2q$ | 4.71 |
| 3 | none required | $w+3U+a_{123}+q$ | 1.61 |
| 3 | $3$ | $3w+4U+a_{123}+q$ | 2 |
| 3 | $2,3,123$ | $11w+12u_1+9u_2+9u_3+a_1+2a_{23}+3q$ | 5.86 |
| 3 | $1,2,3,123$ | $8w+6u_1+6u_2+9u_3+2a_{13}+2a_{23}+3q$ | 5 |

Take ten times the real Gram matrix of
$$
\psi,\quad f_{b_1},\ldots,f_{b_k},\quad f_c,\quad (A_M)_M,\quad (C_M)_M .
$$
Each diagonal equals the product with the state, and the state diagonal is ten. Distinct marks are orthogonal. Cells on the same side are mutually orthogonal. Cells on opposite sides are orthogonal if their masks intersect by triangle freedom. Each mark is orthogonal to the cells missing its index. The vector $f_c$ is orthogonal to every cell, by triangle freedom on the $A$ side and by the separation of $c$ from the $C$ cells. All remaining products are free, subject to the state sums
$$
\begin{aligned}
\sum_{i=1}^k (f_{b_i},f_c)&=w,\\
\sum_M(f_{b_i},A_M)&=u_i,\\
(f_{b_i},f_c)+\sum_M(f_{b_i},C_M)&=u_i,
\end{aligned}
$$
where $(\cdot,\cdot)$ denotes the real part before scaling. The first equation is why we split off $c$ even if other events in $C$ also meet all marks.

[five.py](five.py) checks [five integer contradictions](five.json.gz) by the residual method of [MODEL.md](MODEL.md), with matrix orders from ten to nineteen. For each row the sole scalar inequality assumes its expression is at least the displayed bound. Every coordinate has magnitude at most ten, since each displayed vector has norm at most one. Run `python3 -B -S five.py`. The two- and three-mark arguments need no prior exclusion of any pair type.

## Applying the inequalities

Assume $d_A(c)\ge5$. Since $11L>1$, $A$ has at most ten events. At least five lie outside the covered cells, so $q\ge5L$ and at most five events are covered. We have $w\ge(.942-7/10)/3=121/1500$. The state sum gives $k>0$, and the [leaf bound](../audit30/input/inputs.md) rules out $k=1$. If $k\ge4$, the two neighbor masses $x,y$ of $c$ are at least $5L,4L$. Their remaining mass $1-x-y$ is the smallest of the three. Thus the reciprocal sum increases with either neighbor mass. But with $l=.097$,
$$
w\left(\frac1x+\frac1y+\frac1{1-x-y}\right)
\ge\frac{121}{1500}\left(\frac1{5l}+\frac1{4l}+\frac1{1-9l}\right)>1,
$$
contradicting the sector bound. Hence $k=2$ or $3$.

Every mark $b_i$ has at least three neighbors in $A$. The state, leaf and [two-neighbor inequality](DOUBLETON.md) give this immediately, as $(2\cdot484+868)L\ge1836(.097)>175$.

* For two marks, their two lists in $A$ must intersect because at most five events are covered. Row one gives a contradiction since its expression is at least $15w+35L\ge4.71$.
* For three marks, if at least two events in $A$ meet all three, row two gives a contradiction since $w+16L>1.61$.
* If just one meets all three, some singleton cell is empty. Otherwise the three singleton events, the triple and at most one more event meeting at most two marks would contribute at most eight incidences, fewer than the required nine. Take cell $3$ empty. Row three has expression at least $3w+18L\ge.942+11L>2$.
* Now no event meets all three. At least nine incidences from at most five events require exactly five covered events, at most one of them a singleton. If there is one singleton, label it $1$. All three degrees equal three, so the pair cells $12,13,23$ have counts $1,1,2$ respectively. Row four has expression at least $11w+50L\ge5.86$.
* Otherwise the five events each meet two marks. The degrees are $3,3,4$ after relabelling. The pair cells $12,13,23$ have counts $1,2,2$ respectively. Row five has expression at least $8w+44L\ge(8\cdot5.86+84L)/11>5$.

Every case contradicts a strict inequality. This proves the claimed restriction.

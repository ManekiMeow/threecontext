# A square must meet a degree-three event

**Theorem.** Consider two positive ten-event contexts in a three-context GHZ realization and any triangle-free extension. Suppose every degree between the tens is three or four, and $|10p-1|\le 1/50000$ on these twenty events. Then there is a four-cycle containing an event of degree three between the tens. The third context has arbitrary size and weights. Both fields and all dimensions are covered.

Call a four-cycle a square, and events of degrees three and four low and high respectively. By [the four-cycle theorem](FOUR_CYCLE.md), at least one square exists. By [the intersection bounds](FLAT_HOLES.md), all codegrees are at most two and any two high events on the same side share a neighbor. Also, [each side has a disjoint pair](ALL_INTERSECT.md).

Suppose all squares use only high events. Thus pairs of rows or columns have the following allowed numbers of common neighbors.
$$
\begin{cases}
1,2 & \text{if both are high},\\
0,1 & \text{otherwise}.
\end{cases} \tag{1}
$$

## How many squares can touch a high event?

Fix a high event $x$ with $p$ high neighbors. Write $q$ for the number of events in its own ten with lists disjoint from its list. Write $s$ for the number of squares at $x$. Summing codegrees with the other nine events gives
$$
9-q+s=8+p,\qquad s=p-1+q.
$$
Every square at $x$ uses a different pair of its high neighbors by (1). Thus $s\le\binom p2$, which gives $q\le1$ for $p\le3$.

When $p=4$, the cases $s=5,6$ are excluded by two small Gram tests. Mark the four neighbors and use bits $1,2,4,8$. The full mask in the opposite ten contains just $x$, which sees exactly the marks. There are no masks of size three. The $s$ pair masks occur once each, and for $s=5$ we can omit mask $12$ by relabeling. Since each mark is high, its singleton count is three minus the number of incident pair masks. The empty mask takes the remaining count. These give two contradictions using [the projected Gram matrix](FLAT_HOLES.md) with the full-mask equation at $x$. We have proved
$$
q\le1,\qquad s\le4. \tag{2}
$$

## Choosing a square

Call two distinct squares adjacent if they share an edge. Take a square with the largest number $e$ of adjacent squares. Write $x,y$ for its rows and $b,c$ for its columns. Two squares cannot share two edges, since this would force codegree at least three. Every adjacent square contains $x$ or $y$, so (2) gives $e\le6$.

In the row ten set aside, in order, $x,y$, the two other neighbors of $b$, and the two other neighbors of $c$. The latter two pairs are disjoint by (1). Call them the row wings and the remaining four events outside rows. Dually there are column wings at $x,y$ and four outside columns. Write $X,Y$ for the column pairs at $x,y$. The incidence matrix with block sizes $2,4,4$ now has the form
$$
\begin{pmatrix}
J_2 & K & 0\\
K^T & W & V^T\\
0 & O & Z
\end{pmatrix},
\qquad
K=\begin{pmatrix}1&1&0&0\\0&0&1&1\end{pmatrix},
$$
where $J_2$ is the all-ones matrix of order two and $W,O,V,Z$ are matrices of order four.

The $e$ adjacent squares correspond bijectively to the entries equal to one in $W$. Every such entry gives a square using the wing row, wing column and the two anchors to which they belong. Each of the four two-by-two blocks in $W$ is a partial matching by (1). For example a row meeting both columns in $X$ would share three columns with $x$, including its own anchor.

## Fixing the wings without filling Z

Use a four-bit mask per row of $W,O,V$, in increasing bit order starting at one. Take the seven partial matchings in each two-by-two block of $W$. Discard totals above six, and take the least tuple of masks under exchanges of the two wing pairs, exchanges within each pair, and transposition. Row and column permutations are independent, with the corresponding anchor permutations understood. There are 39 shapes.

To determine $O$, take the pair $X$ of wing columns, and write $u,v$ for their column sums in $W$. Each has its anchor and a degree $d,e'$ in $\{3,4\}$. If its sum in $W$ is positive it is high. Thus the numbers of contacts with outside rows are $a=d-1-u$ and $b'=e'-1-v$. The two columns share their anchor and cannot share a wing row. They may share one outside row only if both are high. With $h=0$ or this possible $h=1$, the four mask counts in order $0,1,2,3$ are
$$
4-a-b'+h,\quad a-h,\quad b'-h,\quad h.
$$
All must be nonnegative and the first is at most one by (2) at $x$. Do the same for $Y$ and align the two lists of four masks in every order. A row missing one pair cannot meet both columns in the other, since it would be low by disjointness and high by its square. Check (1) between each column in $X$ and each in $Y$. Sort the outside rows, which may be freely permuted.

Apply the same procedure to $W^T$ to obtain $V$. Keep the least tuple $(O,V)$ among relabelings preserving $W$, again sorting the outside rows and columns. This gives **1,188 profiles** leaving only $Z$ open.

## Removing impossible lists

Give each row and column its possible ten-bit neighbor lists. Only the four outside rows and columns have any choice, obtained by filling their four unknown positions subject to degree three or four. Repeatedly apply the following necessary conditions in both directions.

1. A proposed list must agree at each position with a possible list on the opposite side.
2. With every other event on the same side, the proposed list must have a possible partner satisfying (1). Each opposite list must be able to agree simultaneously with the two specified lists at its two relevant positions. Also apply the adjacent-square bound below for a pair meeting twice.
3. For a degree-four list at most one other event can be forced disjoint, by (2). If no disjoint pair at all is possible on one side, discard the profile by [the disjoint pair theorem](ALL_INTERSECT.md).

For the second test, suppose the two proposed lists are $L,M$ with $|L\cap M|=2$. For any other event on their side, retain its lists $T$ compatible with both under (1) and missing at least one member of $L\cap M$. If no such list exists the proposed pair is impossible. Its contribution to the number of squares adjacent to the square on $L,M$ is
$$
\begin{cases}
|T\cap L|+|T\cap M|-2,& T\cap L\cap M\ne\varnothing,\\
0,&\text{otherwise}.
\end{cases}
$$
Indeed when $T$ meets one common column, each additional contact in either private list gives exactly one adjacent square. Take the minimum for each other event separately. If the sum exceeds $e$, the pair contradicts the choice of the initial square.

Removing impossible choices until the lists stabilize leaves the following counts. A list becoming empty discards the profile.

| $e$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Profiles | 1 | 1 | 4 | 15 | 84 | 33 | 1 | 139 |

## Simultaneous certificates

For each remaining profile take the intersection of each row's lists as its required contacts and their union as its possible contacts. The [partial-support dual](PARTIAL_DUAL.md) excludes every completion between these bounds simultaneously. This works directly on 134 of the 139 profiles. When a profile has no stored witness, fix the first row with multiple choices to each of its allowed lists in turn, then apply the same removal rules again. No more than three row choices are needed along any branch.

There is one symmetry reduction at the first split for $e=0$. Both $O$ and $V$ then have the four masks $5,6,9,10$. Every wing is low. A first outside row meeting two outside columns must choose two with disjoint masks in $V$, or a low wing would be on a square. The within-pair swaps on the row wings, accompanied by the induced permutations of the outside columns, are transitive on the four singletons and on the two disjoint pairs. They fix $W=0$ and all outside row labels. Thus masks $1,9$ on the four outside columns suffice.

| Rows fixed by splits | Profiles tested | Witnesses |
| ---: | ---: | ---: |
| 0 | 139 | 134 |
| 1 | 10 | 5 |
| 2 | 15 | 8 |
| 3 | 21 | 21 |

Run `python3 -B -S high_squares.py` with ordinary assertions. [The checker](high_squares.py) verifies the two local Gram tests and all 168 integer duals in [the data](high_squares.json.gz). Every missing witness triggers the indicated split. No numerical feasibility decision enters the proof.

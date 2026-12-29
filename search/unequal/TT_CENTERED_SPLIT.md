# How other rows split a small set of columns at 46 contacts

In the [46-contact case](TT_CENTERED46.md), let $H$ be the adjacency between the tens. The following hold in both orientations.

* Any two rows have Hamming distance from three to eight. At distance three, no other row copies either of their patterns on the three differing columns. At distance eight, no other row copies their common pattern on the two agreeing columns.
* If a row has degree seven, every other row sees **one or two** of the three missed columns.
* If a row has degree six, at most one other row sees all four or none of its missed columns, counting both types together.
* If a row has degree three, at most one other row contains its whole list.

The input is just $D=|\det(J-H)|\ge277$. Here is a stronger statement allowing any change of the bordering row and column.

## Changing the border

Let $P$ be any sign matrix of order eleven with $|\det P|=1024D$ for $D\ge277$. Pick two rows $u,v$. Let $I$ be either the set of agreements or the set of disagreements between them.

**Split rule.** Both choices have size between three and eight. For $r=|I|$ equal to three or four, at most $r-3$ of the other nine rows $w$ have $w_j u_j$ constant over $j\in I$.

Indeed, negate $v$ if needed so $I$ is the disagreement set. Normalize the columns to make $u$ positive. Use any column outside $I$ and negate rows to make this column positive too. Such a column exists by nonsingularity. The further row signs do not affect constancy on $I$. After moving the chosen row and column first, the sign matrix is
$$
 \begin{pmatrix}1&\mathbf1^\top\\\mathbf1&J-2X\end{pmatrix}
$$
where $X$ is a binary matrix of order ten with $|\det X|=D$, by subtracting the first row from the others. The row of $X$ corresponding to $v$ has ones precisely in $I$. A row of weight one is impossible by expansion, since every binary determinant of order nine is at most 144 in magnitude by bordering and the [order-ten sign bound](TT_SIGN_UPPER.md#parity-blocks). Weight two is [excluded](TT_CENTERED46.md#a-binary-matrix-with-two-ones-in-a-row). Applying these exclusions to both choices of $I$ gives the size bounds.

For the applications take $P$ bordered as above with $X=J-H$. For the Hamming distance use two rows from the ten. At distance three take the disagreements. A constant product means matching or complementing the first row there. At distance eight take the agreements, which include the original positive border column, fixing the product to be positive. For a single degree condition take $u$ to be the original positive border row. At degree seven or six, $I$ consists of the missed columns. At degree three use the agreements, namely the three contacts **and the original border column**. Constancy then requires positive signs throughout those four positions, so it means containing all three contacts. The general split rule does not require the changed border to represent a physical contact graph.

## A determinant test for the split rule

Move the row of weight $r$ in $X$ first and its ones to the left. Write $a_1,\ldots,a_r,B$ for the remaining nine rows of the corresponding columns and remaining block. Subtract column $r$ from the earlier columns and expand along the first row. Then border the other $10-r$ columns, giving
$$
 W=\begin{pmatrix}1&\mathbf1^\top\\\mathbf1&J-2B\end{pmatrix},\qquad
 Z_0=\begin{pmatrix}0&\cdots&0\\a_1-a_r&\cdots&a_{r-1}-a_r\end{pmatrix},
 \qquad |\det[W,Z_0]|=2^{10-r}D .
$$
For $r=3$ take $Z=Z_0$. For $r=4$ take $Z=Z_0(J/2-I)$, where the multiplier has order three and absolute determinant $1/2$. Set
$$
 G=W^\top W,\quad S=Z^\top Z,\quad E=W^\top Z,\quad
 L=S^{-1/2}E^\top G^{-1}E S^{-1/2}.
$$
By the Schur complement $0\le L<I$, and
$$
 D^2=\frac{\det G}{4^{10-r}}\ T\ \det(I-L),\qquad
 T=\begin{cases}\det S&r=3,\\4\det S&r=4.\end{cases}
 \tag{1}
$$
We will use
$$
 \operatorname{tr}L\ge\frac{\|E\|_F^2}{\|G\|\|S\|},\qquad
 \det(I-L)\le(1-\operatorname{tr}L/(r-1))^{r-1}.
 \tag{2}
$$

As in the [two-ones proof](TT_CENTERED46.md#a-binary-matrix-with-two-ones-in-a-row), group the sign columns of $W$ by parity of negative count, with sizes $m\le n$. The upper bound on $\det G/4^{10-r}$ is $b_m b_n/4^{10-r}$ where $b_j=(8+2j)8^{j-1}$, $b_0=1$.

| $r$ | $m=0$ | $m=1$ | $m=2$ | $m=3$ | $m=4$ |
|---|---:|---:|---:|---:|---:|
| 3 | 3072 | 3520 | 3840 | 4032 | 4096 |
| 4 | 1408 | 1600 | 1728 | 1792 | |

For a violation of the rule, we show below $T\le21$ at $r=3$, $T\le48$ at $r=4$. Thus $n\le6$ in either case by $D\ge277$. As for two ones, a nonzero inner product between classes reduces the product bound to at most $.84$ times its value. A magnitude at least six within a class reduces it to at most $.8$ times its value. Both are impossible since $4096\cdot21=1792\cdot48=86016$ and $.84\cdot86016<277^2$. Thus $G$ is block diagonal with off-diagonal entries $\pm2$ within each block and $\|G\|\le20$ by row sums.

## Three columns

Suppose at least one of the nine triples is constant. In the nonconstant triples let $a,b,c$ count how many times the odd bit occurs in positions one, two, three, respectively. Then $a+b+c\le8$ and
$$
 S=\begin{pmatrix}a+c&c\\c&b+c\end{pmatrix},
 \qquad T=ab+bc+ca\le21.
$$
Only $T\ge19$ suffices for (1), leaving three cases up to permuting the positions.

* For $(a,b,c)=(1,3,4)$ or $(3,3,2)$ both columns of $Z$ have odd support size, so all 16 entries of $E$ are odd. Use $\|S\|\le11$ or $\le7$ by row sums. With $T=19$ or $21$, (1)–(2) give $D^2<277^2$ in either case.
* For $(a,b,c)=(2,2,4)$, $T=20$ and all entries of $E$ are even. A nonzero row $e$ of $E$ has $e S^{-1}e^\top\ge.8$. Indeed $\|S\|=10$ suffices for $\|e\|^2\ge8$, and a single entry $\pm2$ gives $1.2$. Keeping just that sign column in the projection gives $E^\top G^{-1}E\ge e^\top e/10$, since $WG^{-1}W^\top$ projects onto all the sign columns. Then $\det(I-L)\le.92$, impossible in (1). Thus $E=0$.

For $E=0,T=20$ the possibilities $m=2,3,4$ need a small refinement. Each parity block of size $j$ is sign-equivalent to $8I+2J$ unless it contains a triangle whose three signs have negative product. For such a triangle, switch its signs to obtain $12I-2J$ of determinant 864. Each further index has three links $z$ of magnitude two. Its loss on the Schur diagonal is
$$
 z^\top(12I-2J)^{-1}z=1+(\mathbf1^\top z)^2/36\ge10/9 .
$$
Thus the block determinant is at most $864(80/9)^{j-3}$. This suffices at sizes five and six. At size three the triangle gives 864, and at size four it gives either 7680 or 6912 by the exact diagonal loss. Substituting these and the full values $b_j$ in (1) leaves only $76800,77760,80640,81920$ above the threshold, none a square.

## Four columns

Suppose at least two of the nine quadruples are constant. Call a nonconstant quadruple balanced if it has two ones, and a singleton if it has an odd bit. The corresponding rows of $Z$ are signed coordinate vectors for balanced quadruples, and have all three entries $\pm1/2$ for singletons. This follows by the indicated multiplication of $Z_0$. For $b$ balanced quadruples and $s$ singletons we have $b+s\le7$ and
$$
 T=4\det S\le4\left(\frac{b+3s/4}{3}\right)^3.
$$
By the parity table $T\ge277^2/1792$. Thus $b+s=7$ and $s\le1$. Let $b_1,b_2,b_3$ count the balanced rows by coordinate. Then
$$
 T=4b_1 b_2 b_3+s(b_1 b_2+b_2 b_3+b_3 b_1),
$$
by a rank-one update. The only sufficient counts, up to permutations, are as follows.

* At $s=0$ they are $(2,2,3)$, giving $T=48$ and $\|S\|=3$. The third column of $E$ has seven odd entries.
* At $s=1$ they are $(2,2,2)$, giving $T=44$ and $\|S\|=11/4$. Every entry of $E$ is a half-integer of magnitude at least $1/2$.

Thus (2) gives $\operatorname{tr}L\ge7/60$ or $\ge21/220$ respectively. In either case (1)–(2) imply $D^2<277^2$, proving the split rule.

Run `python3 -B -S tt_centered_split.py` for the [rational comparisons and count checks](tt_centered_split.py).

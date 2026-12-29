# An analytic two-neighbor inequality

Use any three positive contexts $A,B,C$ in any dimension, real or complex, and any triangle-free extension of the nonzero overlaps. Suppose $c\in C$ has precisely two neighbors $x,y$ in $A$. Let $d$ be the mass of **all** common $C$ neighbors of $x,y$. Then
$$
484(p_x+p_y)+700p_c+168d\le175. \tag{1}
$$
In particular $484(p_x+p_y)+868p_c\le175$. There are no assumptions about degrees into $B$ or about other shared neighbors.

For $(10,10,11)$ with $|s p_i-1|\le 1/250$ within each size $s$ context, no event in the eleven has degree two towards either ten. The left side of (1) is at least $(249/250)(484/5+868/11)>175$.

## Proof by two squared norms

Use the weighted vectors $f_i$ summing to the unit state $\psi$ in each context and take real parts of Hermitian products. For **any** two events $x,y$ in $A$ put $H=f_x+f_y$, $L=f_x-f_y$, $r=p_x+p_y$. Let $U,D$ sum the weighted vectors of common neighbors in $B,C$ respectively. Write $b_1,b_2$ for the sums of private $B$ neighbors of $x,y$ and $a_1,a_2$ for their private $C$ neighbors. Write $b_\pm=b_1\pm b_2$ and $a_\pm=a_1\pm a_2$.

The state equations give
$$
(H,b_+)=(L,b_-)=r-(H,U),\qquad
(H,a_+)=(L,a_-)=r-(H,D).
$$
Each cell sum has state product equal to its squared norm. Different cells on the same side are orthogonal. Cells on opposite sides with a shared root are orthogonal by triangle freedom, so the only possibly nonzero products across these cells are $(a_1,b_2)$ and $(a_2,b_1)$.

Take
$$
V=11H+5\psi-10U-6D-7b_+-3a_+,\qquad
W=11L-7(b_-+a_-).
$$
Expanding and using the preceding identities gives
$$
7\|V\|^2+3\|W\|^2=175-484r-168\|D\|^2. \tag{2}
$$
For instance, the two free cross terms cancel because $7\cdot7\cdot3=3\cdot7^2$. [doubleton.py](doubleton.py) checks every coefficient independently.

When $c$ sees exactly $x,y$ in $A$, its rank-one projector $P_c$ satisfies $P_cH=P_c\psi=f_c$ by the state equation. It kills $U$ and the private sums and fixes the $f_c$ component of $D$. Hence $P_cV=10f_c$. Keeping just $7\|P_cV\|^2$ on the left of (2) proves (1).

More generally let $R,T$ project onto the two common-neighbor spans in $B,C$. They are mutually orthogonal and kill all four private sums. Projecting both squares in (2) onto both spans gives
$$
484r+168\|D\|^2+7\|11RH-5U\|^2+7\|11TH-D\|^2
+363(\|RL\|^2+\|TL\|^2)\le175.
$$
This version applies even when neither side has a degree-two event.

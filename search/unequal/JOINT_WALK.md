# Two-step counts with the root probability and projection moments

[Generator](joint_walk.py) · [Check](control_walk.py)

Use the physical order $(A,T,B)$, with sizes $(a,t,b)$. This is a
counting identity, for arbitrary sizes, fields and dimensions. It
does not require a maximal extension. At a fixed degree of $x\in A$,
count walks starting at $x$ and passing through $T$. The last event
can be in $A$ other than $x$, or in $B$. Before averaging,
$$
\begin{aligned}
\sum_{y\in N_T(x)}(d_A(y)-1)
 &=\sum_{z\in A\setminus\{x\}} |N_T(x)\cap N_T(z)|,\\
\sum_{y\in N_T(x)} d_B(y)
 &=\sum_{z\in B} |N_T(x)\cap N_T(z)|.
\end{aligned}
$$

Multiply by each of
$1,10p_x,(10p_x)^2,10p(N_T(x)),10p(N_B(x))$ in both equations
and by $10\|P_B f_x\|^2$ in the first. Here $P_B$ projects onto
the span of the events of $B$ and $f_x$ is the state-weighted event
vector. All these terms are available with either choice of second
mark. In particular the square uses the
[pair covariance coordinates](joint_covariance.py). On an edge
the square is available by the two degrees, enough because the left
weight depends only on the middle degree. A pair with positive
common count in $T$ on the right of the second identity is a
nonedge by triangle freedom, so the full profile square is available.

The normalized tables give multiplier $t$ on both left sides and
$a-1,b$ on the respective right sides. Use all orders. Some of these
equations can already hold by other constraints. The test imposes
them explicitly, without adding coordinates.

Run `python3 -B -S control_walk.py`. The control sums over individual
walks in H33 and its two labelled refinements. It compares both sides
of 440 equations by exact arithmetic.

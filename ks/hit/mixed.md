# Four crossings are impossible

In a shortest list of six blockers in dimension ten, divide the
rows into two triples, each sharing a ray. The unions of the
two triples have **at least five rays in common**. The earlier
[three-crossing exclusion](threecross.md) leaves four to check.
Suppose exactly four rays are common to the unions.

By the [triangle argument](triangle.md) three crossings form a
triangle. Each uses only one label on each side, since their labels
are disjoint. By the [pure case](puretriangles.md) the fourth crossing
$w$ carries two labels on one side, say $A$, and one label on side
$B$. Four labels are impossible by the [two-basis theorem](hidden.md).

Name the triangle $x,y,z$ so $x$ has the missing $A$ label of $w$.
Only $x$ can contact $w$. Set
$d=|\langle x,w\rangle|^2\le1/4$ by the [pair bound](../pair_labels.md)
since the pair, if contacting, misses just one label. Keep the
notation $b_x,B,g$ from the pure case and the notation
$a,b,A_0,B_0,L,r_A,r_B$ of the [two-edge proof](twoedges.md).
The edge estimate (2) of the pure case holds on all three triangle
edges unchanged, since the only common crossing neighbour of any such
edge is its opposite triangle vertex. Thus, exactly as for one
triangle in the pure case,
$$
 g-B\le3/4+2d-b_w=-1/4+d+q'_w\le q'_w,\qquad
 q'_w=\|Fw\|^2.                                               \tag{1}
$$
Here $Ew=0$ gives $b_w=1+d-q'_w$.

## Completing lists with one ray deleted

On side $A$ the [angle estimate](twoedges.md) at a crossing is
unchanged. It is trivial at $w$, and at every triangle vertex the
completing $B$ double group is free of crossings. In particular
$$
 2a-L\le\sqrt{r_A}(4+a-b).                                   \tag{2}
$$

For side $B$, write $q_s=\|Es\|^2$ and $q'_s=\|Fs\|^2$ at any
crossing $s$. We claim
$$
 q'_s-\operatorname{Re}\langle Fs,Es\rangle-d_s
 \le\sqrt{r_B q'_s(1-q_s-d_s)},\qquad
 d_x=d_w=d,\quad d_y=d_z=0.                                   \tag{3}
$$
Apply the [trace argument](crosscontact.md) with the two remaining
$B$ singleton groups, and a completing list on side $A$.
At $y,z$ this is the usual completing double group, free of
crossings. At $x$ delete $w$ from the completing double group.
At $w$ take the entire row of the missing $A$ label, deleting $x$.
This also leaves no crossings. In all four cases the three retained
lists seeing $s$ are disjoint, and a contact triangle still hits all
six rows with $s$.

Write $Y$ for the projection onto the retained part of the completing
list. Thus $\|YFs\|^2\le r_B q'_s$ by the trace argument.
Also $Ys=s-Es$ at $y,z$, while
$$
 Yx=x-Ex-P_w x,\qquad Yw=w-P_xw.
$$
Since $w$ is a ray of the completing double group at $x$ and $Ew=0$,
we get $\|Ys\|^2=1-q_s-d_s$ throughout.
Further, $\langle x,Fw\rangle=\langle x,w\rangle$ if they contact
by distinct singleton labels within $B$, and if they do not then
the deleted components vanish. Taking real parts of
$\langle Fs,Ys\rangle$ and applying Cauchy proves (3).

Summing (3) and applying Cauchy and arithmetic-geometric means gives
$$
 B_0-\operatorname{Re}\operatorname{tr}(EFZ)
 \le2d+\tfrac12\sqrt{r_B}(4+B_0-A_0-2d).
$$
Just as in passing from (3) to (4) of the two-edge proof, this yields
$$
 2b-L\le4d+\sqrt{r_B}(4+b-a-2d).                             \tag{4}
$$
If $d=0$ we have both original estimates, giving
$g-B>5/4$ exactly as in the pure case, contrary to (1).

## The pendant case

Now $d>0$. At least one of $e_A,e_B$ is two. Indeed the crossing
Gram matrix minus identity has determinant
$d|\langle y,z\rangle|^2>0$ and trace zero, so it has two positive
and two negative eigenvalues. By [independence](four_independent.md)
the form $Z-P$ has this same inertia on the crossing space.
Consequently $\operatorname{rank}(PE),\operatorname{rank}(PF)\le2$
by [nonnegativity](crossings.md). Since $\operatorname{ran}E\cap\ker P$ lies in $\operatorname{ran}V$,
we have $a\le2$ and likewise $b\le2$. If $e_A=3$ then
$a\ge3-u/3$, strictly if $\operatorname{tr}(EV)>0$ by the
[three-space bound](sign3.md). At higher ranks $a\ge4-u/2$.
Thus $e_A\ge3$ requires $u>3$, and similarly $e_B\ge3$ requires
$v>3$, whereas $u+v\le6$.

If $e_B\ge3$ then $e_A=2$, and the side $A$ estimate (2) gives
$g-B>5/4$ by the same calculation as in the
[one rank two case](pure.md). This contradicts (1).

We are left with $e_B=2$. At $w$, inequality (3) gives
$$
 q'_w-d\le\sqrt{q'_w(1-d)/8},
$$
so $q'_w<1/2$. Indeed for $q'_w\ge1/2$ the left side is at
least $q'_w/2$, and the right side is at most $q'_w/2$, with equality
incompatible since the former requires $d=1/4$ and the latter $d=0$.
Therefore $g-B<1/2$.

Since $g-B=a+b+L-4$, if both ranks are two, (2) gives
$$
 g-B\ge2.64(2-u/9)+1.36(2-v/9)-5.44>1/2
$$
by $u\le5$ and $u+v\le6$. Otherwise $a\ge3-u/3$, and (4) gives
$$
 g-B\ge2.64(2-v/9)+1.36(3-u/3)-5.44-3.28d\ge0.54
$$
by the same bounds and $d\le1/4$. Here we used
$\sqrt{1/8}<0.36$ with $4+b-a-2d\ge0$ by $a\le2$.
This is the final contradiction.

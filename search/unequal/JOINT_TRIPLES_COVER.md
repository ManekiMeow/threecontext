# Four missing events determine the common neighbour

Work in physical order $(C,A,B)$ with sizes $(c,a,b)$. Assume a triangle-free
extension, at least three neighbours from each member of $C$ into $B$,
and distinct $B$-lists within each of $C$ and $A$ separately. For
$(10,10,11)$ the latter follows from [the thirty-event exclusion](../audit30/README.md).
Two rows with the same $B$-list could be merged by summing their
orthogonal event vectors and taking the union of their lists on the other
side. This preserves triangle freedom. The argument below needs no
maximality. It holds for both fields and in every dimension.

## Injection

Fix $y\in C$ of ordered degree $d=(r,t)=(d_A(y),d_B(y))$.
Form the following list of ordered pairs $(y,z)$ within $C$.

* Require $z\ne y$, at least one common $A$-neighbour and
  $D=N_B(y)\cup N_B(z)$ of size four.
* For every $x\in N_A(y)$ with $d_B(x)=b-4$, remove the pairs with
  $z\in N_C(x)\setminus\{y\}$. This removes $k-1$ pairs for
  $k=d_C(x)$.

Indeed, all $B$-lists of members of $N_C(x)$ are contained in
$D_x=B\setminus N_B(x)$ by triangle freedom. Two such lists are
distinct and each has size at least three. Their union must be the whole
four-element $D_x$. Thus the removed pairs qualify, and no pair can be
removed twice. Its union determines the $B$-list of $x$ and hence
determines $x$ by distinctness in $A$. This does not assert uniqueness
of the common $A$-neighbour without the degree condition.

A second test for $t=3$ restricts the initial list to $d_B(z)=3$.
At most one of the $k-1$ partners for each $x$ can have $B$-degree
four, since its list would be $D_x$. Remove exactly $k-2$ eligible
partners for each $x$ with $k\ge3$, choosing arbitrarily if necessary.
This works because the six vectors below do not depend on the choice.
For $t=4$ the first test already uses only partners of degree three.
Together the tests include marks $x$ of degree six towards a ten and
seven towards the eleven. A degree six towards the eleven is outside
this argument.

## Matrix entries and weights

Write $S(U)=\sum_{i\in U}f_i$ for state-weighted vectors, so
$S(C)=S(A)=S(B)=\psi$. Let $P_B$ project onto the span of $B$.
For either list sum ten times the real Gram matrix of
$$
\psi,\quad f_y,\quad S(N_A(y)),\quad S(N_B(y)),\quad
P_Bf_y,\quad S(D)
$$
over the remaining pairs of fixed $d$. This is positive semidefinite.
The first five columns are present in both mark types. In the $(y,x)$
type the third column includes $f_x$. On the $(y,z)$ side the last
column sums all occupied $B$-cells. On the $(y,x)$ side use
$\psi-S(N_B(x))$, equal to $S(D)$ on each removed pair. The projection
uses all cells of $B$ adjacent to $y$ because all other $B$ vectors
are orthogonal to $f_y$.

The pair tables contain unconditional averages over ordered distinct
marks, with the factor ten already included. Multiply the first sum
by $c(c-1)$ and subtract $ca(k-1)$ times the second-root profiles
for the first test, or $ca(k-2)$ for the restricted test. The tests
use the same context order throughout, so averaging over physical
orders of equal sizes needs no further factor. Skip a test if there
are no profiles to subtract.

With `partner=True` append $f_z$ to the first test. On the $(y,x)$
side use $S(N_C(x)\setminus\{y\})$ in that column and weight every
entry involving it by $-ca$, without $k-1$. This gives the off-diagonal
entries by linearity and the diagonal because the $f_z$ are orthogonal.
Keep the six original columns and their multipliers on all other
entries. The restricted test keeps only six columns since it can omit
an unspecified partner.

## Deficits

Sum $10-90p_i\ge0$ over each of the following parts of each context
for each remaining pair, using the [probability cap](../audit30/input/inputs.md).
In $C$ take $\{y\}$ and the rest, separating $\{z\}$ also when
the seventh column is present. In $A$ take $N_A(y)$ and its complement.
In $B$ take $N_B(y)$, $D\setminus N_B(y)$, and $B\setminus D$.
Writing the first six diagonals as $q,Y,U,V,*,W$, the resulting
inequalities assert nonnegativity of
$$
q-9Y,\quad (c-10)q+9Y,\quad
rq-9U,\quad (a-r-9)q+9U,\quad
tq-9V,\quad (4-t)q-9(W-V),\quad (b-4-9)q+9W.
$$
With seventh diagonal $Z$, replace the second expression by
$q-9Z$ and $(c-11)q+9(Y+Z)$. These formulas use orthogonality within
a context and total probability one. When $t=4$ the sixth expression
vanishes on realizations since $D=N_B(y)$.

## Checks and scope

Call [joint_triples_cover.apply(s)](joint_triples_cover.py) only with the
stated list and degree assumptions in every order. No new coordinates
are required. The default adds both six-column tests, with 24 unrestricted
and 13 restricted blocks on `screened(3, 7)` before any further pruning.
Use `triples=False` to skip the second test. The optional seventh column
strengthens only the unrestricted blocks.

Run `python3 -B -S control_triples_cover.py` from the directory of the
other joint model scripts. The [exact control](control_triples_cover.py)
builds pair coordinates from labelled signed flows on three fixed
supports. Each support satisfies the assumptions for the indicated
order. Other directions need not have degree three. Two distinct
marks $x$ have covers sharing a triple, and there are also unmatched
partners. The eleven as $C$ tests a four-element $B$-list and variable
$k$. The control constructs unmatched pairs explicitly and compares
3,346 entries and slacks across three orders and four switch settings.
The formal Gram forms are indefinite. This checks integer identities
and the injection, without claiming physical feasibility or exclusion.

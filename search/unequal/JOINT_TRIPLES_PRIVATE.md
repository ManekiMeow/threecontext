# Matching a private list to a nonedge

This test uses **maximal triangle freedom** in addition to the base
model. It applies for arbitrary context sizes, either field and all
dimensions. No distinct-list or degree bounds are needed.

## A forced intersection

Fix distinct events $x,y$ in $A$. Take $v$ in $C$ adjacent to $y$
and missing $x$. Put
$$
R=N_B(x)\setminus N_B(y),\qquad U=N_C(y)\setminus N_C(x),
\qquad T=N_B(x)\cap N_B(v).
$$
Here $v\in U$. Triangle freedom implies $T\subseteq R$, and the
nonedge $xv$ forces $T$ nonempty by maximality. Thus $|R|=1$ forces
$T=R$. So does $|U|=1$. Indeed each $i\in R$ misses $y$, so they
have a common $C$ neighbor by maximality. This neighbor misses $x$
since $i$ sees $x$, hence belongs to $U$ and must be $v$.

## Gram subtraction

Fix $d=(d_B(x),d_C(x))$ and an integer $r\ge1$. Sum the real Gram
times ten of
$$
\psi,\quad f_x,\quad S_B(x),\quad S_C(x),\quad P_B f_x,
\quad f_y,\quad f_v,\quad S_T,\quad P_T f_x
$$
on the triples just described with $|T|=r$. As usual $S_B(x)$ sums
the event vectors on $N_B(x)$ and $P_B$ projects onto the entire
$B$ span. In the last two columns sum the events in $T$ and
project onto their span. Subtract the same sum on the triples with
$|R|=r,\ \min(|R|,|U|)=1$. By the preceding identity the second
set is a subset of the first. Its last two columns use $R=T$.
The resulting block $G$ is positive
semidefinite. Also sum $10-90p$ on each of three disjoint parts
of each context, nonnegative by the event bound $p\le1/9$. In $A$
take $\{x\},\{y\}$ and the rest. In $B$ take $T,N_B(x)\setminus T$
and the rest. In $C$ take $\{v\},N_C(x)$ and the rest. Their masses
come from the corresponding diagonals, by orthogonality within a
context and total mass one.

* In the first sum mark $x,v$ in order $(A,C,B)$. The choices of
  $y$ are the entire $A$ list of $v$.
* In the second sum mark $x,y$ in order $(A,B,C)$. The choices of
  $v$ are the entire cell $U$.

For a varying column, use its cell sum in all its entries, including
the diagonal by orthogonality within the cell. Multiply all entries
without that column by the cell size. The multipliers on the two
pair averages are $ac$ and $a(a-1)$, respectively. Reordering the
physical contexts in this calculation preserves the averaging even
when sizes coincide.

Call [joint_triples_private.apply(s)](joint_triples_private.py)
after the base model. Skip blocks with no terms to subtract.
Run `python3 -B -S control_triples_private.py` for direct integer
checks on H33 and its two labelled splits. The [control](control_triples_private.py)
constructs the surviving triples and compares every retained entry.
The separate [complex check](review_joint_private.py) reconstructs
the surviving triples with rational arithmetic and compares each of
1,620 matrix entries and 180 scalar rows. The formal input has an
indefinite form, so this check establishes identities only.

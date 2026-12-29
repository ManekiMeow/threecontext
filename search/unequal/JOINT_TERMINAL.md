# Counting both terminal degrees

Fix distinct ordered \(z,w\) in one context \(B\) and write
\(q_z=10-9t_z\), where \(t_z=10p_z\). As \(p_z\le 1/9\),
the following matrix is positive semidefinite over either field,
\[
  \sum_{z\ne w\in B} q_z v(z,w)v(z,w)^\top.
\]
The vector contains all degree indicators of \(z\). For each degree
class in each of \(A,C\), it also contains the number of events in
that class adjacent to \(w\), and the number adjacent to **both**
\(z,w\). Degrees in these classes are ordered towards \(B\) first.

The two-mark averages already give the whole matrix.

* The indicator block is diagonal, with \(b-1\) choices of \(w\)
  at each \(z\), where \(b=|B|\).
* Products involving one counted event \(i\) and the indicator are
  evaluated by marking \(i,z\). There are
  \(d_B(i)-[i\sim z]\) choices of \(w\). If the count requires
  adjacency to both, keep only \(i\sim z\). This also gives the
  diagonal-event contribution \(i=j\) in a product of two counts.
* For distinct counted events \(i,j\), mark them first and let
  \(H=N_B(i)\cap N_B(j)\). The choices of \(w\) are exactly \(H\).
  The possible \(z\) before excluding \(w\) form one of
  \(S=B,N_B(i),N_B(j),H\), according to which counts require
  adjacency to both. Always \(H\subseteq S\), hence the contribution is
  \[
     |H|\sum_{z\in S} q_z - \sum_{z\in H}q_z .
  \]
  The whole-context sum is \(10(b-9)\). For a union of cells use
  their counts and Gram diagonals. In every case multiply pair
  averages by the number of ordered pairs, excluding repeated marks
  in one context.

The [implementation](joint_terminal.py) takes one representative per
endpoint size. Run `joint_terminal.apply(s)` for the whole matrix, or
add `common_only=True` to omit the single-neighbor counts. At sizes
\((10,10,11)\) with degrees in \(\{3,4\}\) this gives two blocks of
order 20 or 12 respectively, with no new variables. Run
`python3 -B -S control_terminal.py` for direct entrywise checks of both
systems using exact sums over endpoint pairs on three known solutions.

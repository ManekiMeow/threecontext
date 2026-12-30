# Fifth-order projector obstructions

## Sixth powers modulo 1801 and 1933

Take $p=1801$ or $1933$, let $H$ be the sixth powers in $\mathbb F_p^\times$ and write
$h=|H|=(p-1)/6$. Write $a\sim b$ when $b-a\in H$. The common neighbours of
0 and 1 are independent. Since translations and multiplication by $H$ act
transitively on directed edges, this graph is $K_4$-free.

**Computer-assisted proposition.** On any nonzero finite-dimensional space
there are no orthogonal projections $Q_a$ satisfying

$$
   \sum_a Q_a=4I,\qquad Q_aQ_b=0\quad(a\ne b,\ a\not\sim b).
$$

In particular one cannot realize the four-basis skeleton with all six
connection sets $H$, even allowing additional orthogonalities. Indeed, the
four rays with the same label would be mutually orthogonal and their sum of
projections would give $Q_a$. The same argument applies to projective
measurements with any ranks.

**Moments.** Put $R=p^{-1}\sum_a \operatorname{tr}Q_a$, the positive
average rank. Write $[a_0\dots a_k]$ for the real trace of
$Q_{a_0}\dots Q_{a_k}$, averaged over simultaneous substitutions
$a_i\mapsto sa_i+t$, $s\in H,\ t\in\mathbb F_p$, and multiplied by
$h/(3R)$. The averaging does not require the projectors to be covariant.
Words agree under rotations, reversal and those substitutions. Adjacent
repetitions collapse, also across the end of a word. We have
$[0,1]=1$ since $\sum_{a\in H}[0,a]=3[0]$.

The vector $x$ lists four-letter words with all four cyclic steps in
$H$, identified by these symmetries. It includes words with opposite
positions equal. Put $N_a=H\cap(a+H)$. For $c\in N_1$, a linear form
$r_c$ on $x$ satisfies

$$
   r_c x=\sum_{d\in N_c}[0,1,c,d]=2[0,1,c].
$$

The code chooses one such form per triangle orbit. Rotation and reversal
allow all permutations of three letters. The system $Ex=b$ consists of

$$
\begin{split}
 \sum_{t\in H}[0,1,0,t]&=3,\qquad
 \sum_{c\in N_1} r_c x=4,\\
 \sum_{d\in N_a}[0,u,a,d]
   &=
   \begin{cases}
     r_u x & a=1,\\
     0 & a\ne1
   \end{cases}
   \quad (u\in N_a),
\end{split}
$$

where $a$ ranges over one representative per nonzero multiplicative
coset, with 1 representing $H$. For the last line sum over all $d$
and subtract the two endpoint terms. The first line follows likewise by
completeness.

**The larger Gram matrix.** Consider the Hilbert–Schmidt Gram matrix of
$Q_0 Q_s Q_{s(1-w)}$, $s,w\in H$, averaged and normalized as above.
Its entry for rows $(s,w)$ and $(st,v)$ is

$$
  B_t(w,v)=[0,1,c,d,t],\qquad c=1-w,\quad d=t(1-v).
$$

Thus it is a real PSD block circulant of order $h^2$. Also
$\operatorname{tr} B_1=\sum_{w\in H}[0,1,1-w,1]=3$. When
$c=d$, the entry is $[0,1,c,t]$ from $x$. When $c\sim d$, the
entry is taken from a second vector $y$ of five-letter words, using the
same symmetries. All other entries vanish.

Let $(Cy)_{t,w}$ sum the genuine five-letter terms over $v$. Then
$Cy=Sx$, where

$$
  (Sx)_{t,w}=
   \begin{cases}
     2[0,1,c,t] & c\sim t,\\
     (3/2)r_t x & c=t,\\
     0 & \text{otherwise}.
   \end{cases}
$$

Indeed one sums over all labels $d$ and deletes the terms $d=c,t$,
which coincide when $c=t$. The verifier stores $A=2S$.
To identify the five-letter words it considers the five directed steps
$(1,-w,d-c,tv,-t)$. For each cyclic order and its reversal, normalize
the first step to 1 and read off $(t,w,v)$ in that order. The minimum
code in discrete logarithms to a fixed generator of $H$ indexes the orbit.

**Certificate.** The checker constructs integer matrices $M_t$ with
$M_{t^{-1}}=M_t^T$, and integer vectors $z,\lambda$. It checks that
summing the entries of $M$ over occurrences of each word gives the
coefficient vectors

$$
   E^T\lambda-S^Tz\quad\text{on }x,\qquad C^Tz\quad\text{on }y.
$$

Consequently $\sum_t\langle M_t,B_t\rangle=b^T\lambda=\beta$.
It also checks that the block circulant with blocks $M_t$, shifted by
$kI$, is PSD. The inner product of that matrix with the Gram matrix,
divided by $h$, must be nonnegative but equals

$$
  \beta+3k=
  \begin{cases}
     -764244+3\cdot254747=-3 & p=1801,\\
     -291556+3\cdot97185=-1 & p=1933.
  \end{cases}
$$

**Exact PSD test.** Let $D_t=M_t+\mathbf{1}_{t=1}kI$. In generator order
the blocks to check are the $h$ Fourier sums of $D_t$. Conjugate pairs
require only $h/2+1$ checks. For each frequency the checker approximates the
Fourier block multiplied by an integer scale $L$ by a Gaussian-integer
matrix $F+iG$. Each component of each scaled root of unity is
approximated within one unit. This follows by the rational cosine series
on the first quadrant and Machin's formula with alternating-series
remainders. The error matrix has every absolute row sum bounded by

$$
   e=2\max_w \sum_{t,v}|D_t(w,v)|.
$$

For an integer complex matrix $U+iV$ proposed by a numerical Cholesky
factorization, the exact Hermitian difference
$F+iG-(U+iV)(U+iV)^*$ has each diagonal larger than the off-diagonal
absolute row sum plus $e$. This proves positivity by diagonal dominance.
The integer operations include size checks before the matrix products
and row sums. All floating-point computations, including those using the
seed file, only propose witnesses. The proof checks their defining
conditions using integers.

Run `python ks/multiplier_fifth.py 1801` and `python ks/multiplier_fifth.py 1933`
with NumPy and assertions enabled.
Setting `OPENBLAS_NUM_THREADS=1` is helpful on machines with many cores.

## Fifth order on the Klein four group

The other index-six pattern has six difference sets in the order
$K,g^2K,g^4K,g^4K,g^2K,K$. It has a larger symmetry group than is
apparent from the four bases. This gives another application of the
same fifth-order argument.

Identify the four parts with $V=\mathbb F_2^2$, written $0,1,2,3$ with
addition by bitwise XOR. Vertices are now elements of
$V\times\mathbb F_p$. **Do not aggregate projections** here. Take
$Q_x$ to be the projector at vertex $x$, so each part has sum $I$.
Let $h=(p-1)/2$ and let $A$ act by simultaneously cycling $1,2,3$
and multiplying the field coordinate by $g^2$. The cycle is linear
on $V$. Put $e=(1,1)$, $H_i=A^i e$ and $H=\{H_i:0\le i<h\}$.
The permitted differences are precisely $H$. This is a symmetric
set as $12\mid p-1$ and $-H_i=H_{i+h/2}$. The stabilizer generated by
$A$ acts freely and transitively on the $h$ steps. Here and below
$h$ counts **all three** classes together.

Average words under translations of the product group and powers of
$A$, using the same normalization $h/(3R)$ with $R$ the mean rank
over the $4p$ vertices. Then $[0,e]=1$. For a cyclic word, list its
step exponents in $H$. Rotating, reversing and subtracting the first
exponent implements the word symmetries. On reversal, the common
additive $h/2$ disappears in this subtraction.

Use the same four-letter equations with $e$ in place of $1$ and
one representative $a$ per orbit of nonzero vertices under $A$.
The quantity $r_c x$ still stands for $2[0,e,c]$. We can resolve the
identity in each part separately. Thus $\sum_{t\in H}[0,e,0,t]=3$
splits into three sums of one, and $\sum_{c\in N_e}r_c x=4$ into
two sums of two. For $b\in N_a$, sum $2[0,b,a,d]$ over common
neighbours $d$ in one part different from the parts of $0,a$.
The result is $r_b x$ if $a=e$ and zero otherwise.

In the block indexed by $t=H_i$, with row $w=H_j$ and column $v=H_k$,
put $c=e-H_j$ and $d=H_i-H_{i+k}$. Its entry is $[0,e,c,d,t]$.
This is the same positive Gram construction using the paths
$Q_0 Q_{H_s} Q_{H_s-H_{s+j}}$. For each $i,j$, split the sum over
$k$ by $k\bmod 3$. This fixes one of the three possible parts of $d$
different from the part of $t$. The sum of the **genuine** five-step
entries in that part is

* $[0,e,c,t]$ if $c\sim t$ and the chosen part differs from that of $c$,
* $[0,e,t]=r_t x/2$ if $c=t$,
* zero otherwise.

This follows by inserting the identity in that part and deleting the
coincidence term $d=c$ when present. The case $d=t$ is already
absent. Equivalently these three sums combine to the previous
$Cy=Sx$ equation, now with separate multipliers on the three rows.

For $p=601$ the [Klein group checker](multiplier_klein.py) constructs
1,620 four-letter variables and 332,672 genuine five-letter variables.
The exact certificate has $\beta=-674640$ and $k=224879$, giving
$\beta+3k=-3$. Run `python ks/multiplier_klein.py` to verify it.

## Finding a fifth-order seed

This optional search description is independent of the verification argument.
Use the notation of `multiplier_fifth.md`. Let $\Phi(x,y)$ insert words into
the array of blocks $(B_t)_t$, putting zero in all other locations.
Let $\mathcal A$ be the affine image subject to $Ex=b$ and $Cy=Sx$.
Let $K$ be the cone of arrays representing positive semidefinite block
circulants. Use the ordinary Frobenius norm on the arrays.

The columns of $\Phi$ have disjoint support, so
$\Phi^*\Phi=\operatorname{diag}(D_x,D_y)$ with positive diagonal matrices
counting occurrences. Projection onto $\mathcal A$ takes a weighted
least-squares solve. First compute
$$
  W=(ED_x^{-1}E^T)^+,\quad L=D_x^{-1}E^T W,\quad
  P=(I-LE)D_x^{-1}.
$$
If $(g_x,g_y)=\Phi^*V$, put
$x_0=Pg_x+Lb$, $y_0=D_y^{-1}g_y$. Solve
$$
 (CD_y^{-1}C^T+SPS^T)z=Cy_0-Sx_0
$$
by conjugate gradients applied implicitly. Then the projection is
$\Phi(x_0+PS^Tz,y_0-D_y^{-1}C^Tz)$. For the direction space
$\mathcal A-\mathcal A$ use the same procedure with $b=0$.
Project onto $K$ by a Fourier transform, clipping the negative eigenvalues
in each block, and transforming back.

For a primal starting point run Douglas–Rachford iterations
$$
  B=\Pi_{\mathcal A}R,\qquad
  R\gets R+\Pi_K(2B-R)-B.
$$
The runs used around 20 iterations from a fourth-order warm start.
To refine $B$ one can apply a few projected gradient steps for
$\frac12\operatorname{dist}(B,K)^2$. The gradient is
$-\Pi_K(-B)$. At a closest pair, $V=\Pi_K(-B)$ is PSD and
orthogonal to $\mathcal A-\mathcal A$. It satisfies
$\langle V,B\rangle=-\|V\|^2$.

Numerically approximate this separator by alternating projections or
Douglas–Rachford on $K$ and the orthogonal complement of
$\mathcal A-\mathcal A$. Subtraction of the direction-space projection
above gives the latter projector. Its output has orbit sums
$(E^T\lambda-S^Tz,C^Tz)$, where
$\lambda=L^T(g_x+S^Tz)$. A negative value of $b^T\lambda$ also allows
a positive diagonal shift up to $-b^T\lambda/3$.

Only a warm-start pair $x,y$, final multipliers $z,\lambda$,
a scale ratio and a small iteration count are needed. Quantize the primal
arrays and the multipliers separately. From $\Pi_K(-\Phi(x,y))$ the
verifier runs several Douglas–Rachford steps with the prescribed orbit sums
held fixed, then enforces the sums in integers. No convergence assumption
or tolerance enters its acceptance test.

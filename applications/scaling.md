# Scalable quantum advantages from H33

Distributing one H33 system to each of $N$ players gives a Bell game using the three existing measurements. On a grid, two
of the settings also supply the readouts for a constant-depth hidden linear function circuit. Asking one sender to reproduce
$k$ independent uses of the entire H33 preparation table gives a different advantage that uses all 33 preparations.

Independently repeating the original optical measurement on $\psi^{\otimes N}$ has an exact local classical simulation. At
each site draw a uniform integer from 0 through 35 and return its residue modulo 9 for the point context or modulo 12 for
the chosen line context. This gives exactly the uniform event outcomes and zero completion probability. The resources
driving the separations below are, respectively, entanglement between sites, coherent gates between neighbours, and a bound
on the transmitted message.

| Task | Quantum resources and performance | Classical comparison |
|---|---|---|
| Three-question parity game, $N\ge 2$ | A shared entangled state and one H33 measurement per player. Optimal win probability $(2+\sqrt3)/4$ with a promise, or $7/8$ with every question tuple sampled. | Shared coins, no communication. In both games the optimum is $\tfrac12[1+(2/3)^{N-1}]$. Two cooperating groups can win at most $5/6$. |
| 2D hidden linear function on $n$ sites | Product input, up to four layers of controlled entangling gates on grid edges, and one H33 readout per site. Success 1. | Bounded-fan-in randomized circuits need depth $\Omega(\log n)$ for high worst-case success, by Bravyi, Gosset and König. |
| Exact one-way sampling of $k$ H33 systems | A quantum message of dimension $20^k$ suffices, using product states and measurements. | Exactly $21^k$ classical message values with unlimited shared randomness, allowing a joint encoder and a joint decoder. |

## 1. A parity game using all three H33 measurements

On one site, record $+1$ for any original event of the chosen context and $-1$ for any of its completion outcomes. This
measures $O_j=2\Pi_j-I$, where $\Pi_j$ projects onto the span of the original events of context $j$. Every outcome is
counted. The particular completion basis is immaterial.

**An explicit encoding.** Use the real, positive-overlap gauge of the canonical H33 Gram matrix. Choose two parallel affine
lines, labelled 0 and 1, with unit rays $B_0,B_1$ and $C_0,C_1$ in the two line contexts. Set

$$
b=(B_0-B_1)/\sqrt2,\quad c=(C_0-C_1)/\sqrt2,\quad
a=b+c,\quad d=(b-c)/\sqrt3.
$$

The H33 overlaps give $\langle b,c\rangle=-1/2$, so $a,d$ are orthonormal. The six point rays on the two lines have overlaps
$\pm1/\sqrt6$ with $a$ and zero with $d$. The other three have zero overlap with both, hence $\Pi_A a=a$ and $\Pi_A d=0$.
Also $\Pi_B c=-b/2$ and $\Pi_C b=-c/2$. Consequently the plane spanned by $a,d$ is invariant under all three measurements at
the level of the two outcome projectors. In the ordered basis $(a,d)$ their signed observables are

$$
O_A=Z,\qquad O_B=-Z/2+\sqrt3 X/2,\qquad O_C=-Z/2-\sqrt3 X/2,
$$

where $Z=\operatorname{diag}(1,-1)$ and $X$ exchanges $a$ and $d$. These are three qubit measurement axes $120^\circ$ apart.
The two independent orthonormal zero-sum contrasts of the three parallel lines give two such planes per direction, eight in
total. This is an explicit choice of the trine planes in Proposition 1.7. Any one suffices for the game. The original
single-system GHZ ray $\psi$ gives $+1$ on all three measurements. [H33 normal form](../exclusions/02-projection-bound.md) ·
[H33 coordinates](../ks/h33model.py)

**Theorem 2.3 (three-question H33 parity games).** Each of $N\ge2$ players gets one private trit $x_i$, standing for
$A,B,C$, and returns a sign. The referee chooses the residue $s$, then draws uniformly among tuples with
$\sum_i x_i=s\bmod3$. The desired product of the answers is $+1$ for $s=0$ and $-1$ otherwise. Each player uses all three
H33 settings in both versions.

| Residues $s=0,1,2$ | Local optimum | Quantum optimum |
|---|---|---|
| $(1/2,1/2,0)$ | $\tfrac12[1+(2/3)^{N-1}]$ | $(2+\sqrt3)/4\approx 0.9330$ |
| $(1/2,1/4,1/4)$ | $\tfrac12[1+(2/3)^{N-1}]$ | $7/8=0.875$ |

The local bound allows arbitrary shared randomness independent of the questions. The quantum optimum ranges over arbitrary
shared states, dimensions and local binary measurements. The promised version belongs to the three-setting GHZ Bell tests
studied by Żukowski and Kaszlikowski. For $N=2$ its six allowed question pairs form the three-setting chained Bell game. H33
supplies the three measurements and the explicit local encoding.
[Żukowski and Kaszlikowski, Phys. Rev. A 56, R1682 (1997)](https://doi.org/10.1103/PhysRevA.56.R1682)

Sampling a trial costs the referee $N-1$ independent uniform trits and one residue draw. The residue fixes the last trit.
Only one win bit needs to be recorded. With independent trials, estimating the win probability to fixed additive precision
and confidence takes a number of trials independent of $N$.

*Classical proof.* Put $\omega=e^{2\pi i/3}$ and $t_\delta(x)=\operatorname{Re}(e^{i\delta}\omega^{\sum_i x_i})$. Take
$\delta=\pi/6$ for the promised version and $\delta=0$ for full support. Let $E(x)$ be the mean product of the answers on
questions $x$. With the expectation now taken over **independent uniform** trits, set $S_N=\mathbb E[t_\delta(x)E(x)]$. The
game samples in proportion to $|t_\delta|$ and asks for its sign. Since $\mathbb E|t_\delta|=2\cos(\delta)/3$, the win
probability is $1/2+3S_N/(4\cos\delta)$. Fixing all coins leaves sign tables $f_i$. Then

$$
S_N=\operatorname{Re}\left[e^{i\delta}\prod_{i=1}^N
       \frac{f_i(0)+\omega f_i(1)+\omega^2 f_i(2)}{3}
       \right]\ \le\ \cos(\delta)(2/3)^N .
$$

Each numerator is zero or twice a signed cube root of unity. The nonzero products thus have phase a multiple of $\pi/3$
before the shift by $\delta$. Taking $(+1,-1,-1)$ at every site attains the bound.

*Quantum strategy.* Write $|\pm_Y\rangle=(a\pm i d)/\sqrt2$. The observable for question $x$ sends $|+_Y\rangle$ to
$\omega^x|-_Y\rangle$ and conversely with the conjugate phase. Distribute the multipartite cat state

$$
|\Gamma_N(\delta)\rangle=(|+_Y\rangle^{\otimes N}+e^{-i\delta}|-_Y\rangle^{\otimes N})/\sqrt2 .
$$

Its correlation is $E(x)=t_\delta(x)$, giving $S_N=\mathbb E[t_\delta^2]=1/2$. For the promised version the players win with
probability $(2+\sqrt3)/4$ on *each* allowed tuple. The ratio of the quantum to local **biases** $2p-1$ is $(3/2)^N/\sqrt3$
for this version and $(3/2)^N/2$ for full support.

The state has real amplitudes in the original H33 coordinates up to a global phase. In fact
$e^{i\delta/2}|\Gamma_N(\delta)\rangle=\sqrt2\,\operatorname{Re}(e^{i\delta/2}|+_Y\rangle^{\otimes N})$. In the FPGA's
balanced basis file, orient each line ray so its inner product with the stored $\psi$ is positive before taking differences.
The recorded measurements and outcome bins then apply directly. [Laboratory basis conventions](../H33/README.md)

**Two-site protocol.** Prepare the maximally entangled pair with real coefficients

$$
\frac{1}{\sqrt2}\big[\cos(\pi/12)(|aa\rangle-|dd\rangle)-
                       \sin(\pi/12)(|ad\rangle+|da\rangle)\big].
$$

Draw uniformly from six setting pairs. Require equal signs on $AA,BC,CB$ and opposite signs on $AB,BA,CC$. Each allowed pair
wins with probability 93.30% under the ideal model, a 9.97 percentage-point margin above the classical $5/6$.

*Quantum upper bound.* Group sites $2,\ldots,N$ and average their joint sign observable conditional on their trits summing
to $y\bmod 3$ under the uniform distribution. This gives a contraction $D_y$. For a purified state $\phi$ the remaining
correlations are inner products between $(O_x\otimes I)\phi$ and $(I\otimes D_y)\phi$, each of norm at most one. The real
$3\times3$ matrix $T_{xy}=\operatorname{Re}(e^{i\delta}\omega^{x+y})$ satisfies $TT^T=\tfrac94(I-\mathbf1\mathbf1^T/3)$ by
summing over $y$. Its operator norm is $3/2$. Cauchy–Schwarz on the three stacked vectors on each side gives
$S_N\le(\sqrt3)(3/2)(\sqrt3)/9=1/2$.

**What the games certify.** Allow arbitrary cooperation inside each of $r$ disjoint groups, with classical shared coins
between groups. Fix the coins. Averaging each group's product of answers at fixed residue gives three real numbers in
$[-1,1]$. The score is linear in each group's three numbers when the others are fixed, so its maximum occurs at sign tables.
Applying the classical proof with $r$ factors gives $S_N\le\cos(\delta)(2/3)^r$. Cooperation within groups attains the bound
by choosing their product to be $+1$ exactly at residue zero. Mixtures of bipartitions still have $p\le5/6$, including all
biseparable quantum strategies with local measurements. A measured win probability above $5/6$ therefore certifies genuine
$N$-party Bell nonlocality under the usual independent-referee and separated-party assumptions.

**Classical depth after the questions arrive.** Even a circuit with arbitrary wiring and shared coins has a bound. For
fan-in $K\ge2$ and depth $D$, each of its $N$ output signs depends on at most $L=K^D$ input trits once the coins are fixed.
Join two inputs when some output can depend on both. The resulting graph has at most $N\binom{L}{2}$ edges. It has an
independent set of size at least

$$
r=\left\lceil\frac{N}{1+L(L-1)}\right\rceil.
$$

Indeed, keep vertices that occur before all their neighbours in a random order and apply convexity to the sum of
$1/(1+\deg v)$. Condition on the other uniform trits in $S_N$. Each output then depends on at most one remaining trit, so
their product factors into $r$ sign tables. The fixed inputs supply a cube root of unity, which preserves the phase bound.
This proves $p\le1/2+(3/4)(2/3)^r$. In particular, success above $5/6$ requires $K^D(K^D-1)\ge N-1$, hence logarithmic depth
for fixed $K$. The quantum game uses one online measurement layer **given** the cat state. The cost to prepare it belongs to
the experimental resource budget. Section 2 gives a depth separation starting from a product state.

**Visibility.** If the observed parity correlators are $E(x)=v\,t_\delta(x)$, the win probability is $1/2+3v/(8\cos\delta)$.
In the promised game, beating all local strategies requires $v>\sqrt3(2/3)^N$, and beating the two-group bound requires
$v>4/(3\sqrt3)\approx0.770$. For full support these thresholds are $2(2/3)^N$ and $8/9$. Independent symmetric output flips
of probability $e$ give $v=(1-2e)^N$. This distinction matters when extrapolating a fixed readout fidelity to many parties.

## 2. An H33 readout for shallow quantum circuits

**Proposition 2.4 (logical Pauli readout).** Choose one B-line $u=B_0$ and the two C-lines $C_1,C_2$ distinct from it in the
same parallel class. Set

$$
v=(C_1+C_2)/\sqrt2,\quad P=|u\rangle\langle u|,\quad
Q=|C_1\rangle\langle C_1|+|C_2\rangle\langle C_2|.
$$

The H33 overlaps give $\langle u,v\rangle=1/\sqrt2$, $Qu=v/\sqrt2$ and $Qv=v$. On $\operatorname{span}(u,v)$, $P,Q$ are
rank-one projectors onto $u,v$. In the orthonormal basis $(u,\sqrt2v-u)$ the reflections $X_L=2P-I$ and $Y_L=2Q-I$ have
matrices $Z$ and $X$, respectively. They anticommute. Use $Z_L=-iX_LY_L$ as the third logical axis. Physically, B returns
$+1$ just for $B_0$, and C returns $+1$ just for $C_1$ or $C_2$. The other outcomes return $-1$. These are final
measurements, so the apparatus may resolve the individual outcome before combining the bins.

As a direct comparison with the $N$-player GHZ experiment, these two settings play the usual promised parity game perfectly
on a logical GHZ state in the $Z_L$ basis. The questions are uniform binary strings of even weight, and the requested sign
is $(-1)^{|x|/2}$. The local winning probability is $1/2+2^{-\lceil N/2\rceil}$, since its bias is the maximum of
$2^{1-N}\operatorname{Re}\prod_i[f_i(0)+i f_i(1)]$. The three-question games in Section 1 instead use the same
event-versus-completion rule at every site.
[Experimental protocols](https://github.com/quantumlib/ReCirq/tree/19f2df5b51f5ee4e4f31c617b1a2246a0b4e2bd5/recirq/contextuality)
· [arXiv:2512.02284](https://arxiv.org/abs/2512.02284)

**Product-state circuit.** On an $n$-site square grid the input consists of arbitrary bits $J_{uv}$ on edges and $h_v$ on
vertices. For bit strings and addition over $\mathbb F_2$, define

$$
q(s)=\sum_v h_v s_v+2\sum_{uv}J_{uv}s_us_v\bmod 4,\qquad
L_q=\{a:q(a+s)=q(a)+q(s)\bmod4\ \text{for all }s\}.
$$

The required output is any $z$ with $2z\cdot a=q(a)\bmod4$ for every $a\in L_q$. The H33 implementation is as follows.

1. Prepare the H33 ray $u=|+_{X_L}\rangle$ at every site.
2. Apply a logical controlled-$Z_L$ on each edge with $J_{uv}=1$. The square grid has four matchings, so four gate layers
   suffice. Each gate acts on two adjacent fixed-dimensional systems, with unitary extension off the logical subspace.
3. At site $v$ measure $X_L$ for $h_v=0$ and $-Y_L$ for $h_v=1$ using the B or C bins above. Record the sign as
   $(-1)^{z_v}$.

To see that the output is valid, write $S_L=\operatorname{diag}(1,i)$ in the logical $Z_L$ basis. Since
$S_L^\dagger X_L S_L=-Y_L$, this is equivalent in distribution to applying the diagonal phases and measuring every site in
$X_L$. The amplitude is $2^{-n}\sum_s i^{q(s)}(-1)^{z\cdot s}$. Shifting by $a\in L_q$ multiplies this sum by
$i^{q(a)}(-1)^{z\cdot a}$, so every nonzero amplitude satisfies the constraints. Bravyi, Gosset and König's lower bound for
this same input-output relation gives $\Omega(\log n)$ depth for bounded-fan-in randomized classical circuits achieving
success greater than $7/8$ on every input. The quantum circuit has constant depth including product-state preparation. The
logical circuit is Clifford and has a polynomial-time classical simulation. The separation concerns depth. H33 supplies the
preparation, readouts and outcome bins. [arXiv:1704.00690](https://arxiv.org/abs/1704.00690) ·
[Qiskit reference circuit](https://github.com/Qiskit/qiskit/blob/359d565f012bbf86380806959a41e1021bc89a0a/qiskit/circuit/library/hidden_linear_function.py)

**Noise and the 2019 result.** Bravyi, Gosset, König and Tomamichel use magic-square correlations for a one-dimensional
ideal separation and an encoded three-dimensional construction for the noisy task. There is a conditional transfer of their
noisy construction. Identify each of their physical qubits with the H33 plane by an isometry $V$. Implement their gates on
these planes, and assume leakage-free noise whose restriction is their local stochastic Pauli model below threshold.
Replacing each Pauli by its conjugate under $V$ preserves its set of affected sites on the code. Every noise trajectory
therefore has the same output law as in their theorem, including the syndrome bits their relation uses. Establishing these
noise and gate hypotheses for H33 hardware remains an experimental problem. The visibility calculation in Section 1 concerns
the Bell test only. [arXiv:1904.01502](https://arxiv.org/abs/1904.01502) ·
[Published paper](https://doi.org/10.1038/s41567-020-0948-z)

**Experimental scope.** The 2025 preprint reports both a many-player GHZ experiment and a 2D hidden linear function
experiment. Its companion software labels the instance-dependent classical-depth estimate for the latter *conjectured*. The
asymptotic worst-case lower bound above comes from the 2017 theorem. Both circuit and Bell protocols operate in a qubit
subspace at each site. The current classical or attenuated-light single-system experiment implements the local basis
overlaps. The Bell test additionally needs a shared entangled state and separated readouts, and the grid task needs genuine
two-site logical entanglers. [arXiv:2512.02284](https://arxiv.org/abs/2512.02284) ·
[Experimental code](https://github.com/quantumlib/ReCirq/tree/19f2df5b51f5ee4e4f31c617b1a2246a0b4e2bd5/recirq/contextuality)

## 3. Exact communication for the full H33 table

**Theorem 2.5 (one-way H33 sampling with shared randomness).** Alice receives $k$ preparation labels $\mathbf i$. Bob
receives an arbitrary $k$-tuple of context queries $\mathbf q$. He must sample the exact product conditional distribution
from one joint message sent before Alice learns any query. There is no prior entanglement. The optimal worst-case classical
alphabet with shared randomness has $21^k$ values. A quantum message of dimension $20^k$ suffices. This holds for merged
completion outcomes and for the individually resolved outcomes of the canonical H33 bases.

*Proof.* For each input tuple, let the referee draw each query uniformly from the two contexts **other than** the input's
own context in that coordinate. Define $F_k$ as the **sum** over all input tuples of the conditional probability that every
output is a completion. A point has mean completion probability $2/3$ on its two other contexts. A line has mean $5/8$. This
follows from the H33 squared overlaps, whose off-diagonal row sums are $2/3$ and $3/4$ respectively. Thus the exact target
gives

$$
F_k=\big[9(2/3)+24(5/8)\big]^k=21^k .
$$

Fix all coins of a classical protocol, including private response randomness. Exact target statistics imply that almost
every seed answers every own-context coordinate correctly for every input and joint query, since there are only finitely
many. Let $S$ be the inputs assigned to one message. In coordinate $t$, each represented context has just one possible label
in $S$. Otherwise querying that context forces two different answers from the same message at the same joint query. Write
$h_t$ for the number of represented contexts in coordinate $t$. Then $|S|\le\prod_t h_t$. Any query using such a context in
coordinate $t$ forces an event as the answer there, for all members of $S$. For each input in $S$, at most $3-h_t$ of its
two other contexts can therefore allow a completion at $t$. The contribution of this message to $F_k$ is at most

$$
|S|\,2^{-k}\prod_t(3-h_t)
\ \le\ \prod_t \frac{h_t(3-h_t)}{2}
\ \le\ 1,
$$

because $h_t\in\{1,2,3\}$ in a nonempty group. Summing over messages and averaging over coins proves $m\ge21^k$, including
protocols that correlate every coordinate. Independently running the one-copy 21-message protocol in each coordinate gives
equality. Sending the product of the rays attains the quantum upper bound. With only private coins, the event table is the
tensor product of $k$ rank-33 matrices and the exact classical alphabet is $33^k$.
[One-copy proof and fine-outcome allocations](../H33/communication.md)

In fixed-length communication this gives $\lceil k\log_2 21\rceil$ classical bits versus at most $\lceil k\log_2 20\rceil$
qubits. The first strict binary gap between these two protocols is at $k=3$, with **14 bits versus 13 qubits**. The alphabet
ratio grows at least as $(21/20)^k$, and the guaranteed additive saving grows as $k\log_2(21/20)+O(1)$. This experiment uses
all $3^k$ joint queries.

The one-copy trace bound also gives $(33^2/57)^k\le d_k\le20^k$ for the minimum quantum dimension. For each tuple
$\mathbf j$ let $E_{\mathbf j}$ be its effect on the fully matching joint query. Perfect own-query answers imply
$E_{\mathbf j}\ge\rho_{\mathbf j}$ at almost every seed. With $R=\sum_{\mathbf i}\rho_{\mathbf i}$, Cauchy–Schwarz gives
$33^{2k}/d_k\le\operatorname{tr}(R^2)\le\sum_{\mathbf i,\mathbf j}\operatorname{tr}(\rho_{\mathbf i} E_{\mathbf j})$. The
mean of the last sum is $57^k$ by the product table. At $k=2$ the lower bound already exceeds 256, so both models require
nine binary units. At $k=3$ it exceeds 4096, proving that 13 qubits are necessary as well as sufficient. The exact minimum
quantum dimension for general $k$ remains open.

**Imperfect data.** For any conditional table define $E_k$ by summing, over every input and every joint query, the
probability of getting at least one own-context coordinate wrong. Then $F_k-E_k\le m$ for any $m$-valued classical protocol.
At a fixed seed remove each input row with an own-context error on some query. Each removed row contributes at most one to
$F_k$ and at least one to $E_k$. The message argument applies to the remaining rows. At $k=1$ this recovers the existing
linear witness $W$. With uniform input tuples the target all-completion probability on the referee's other-context queries
is $(21/33)^k$, so observing this witness at large $k$ has its own sampling cost.

A physical communication test must enforce the dimension of the transmitted system. The homodyne amplitude vector available
to the H33 FPGA can carry a larger classical alphabet.
[Single-copy experiment and message model](../H33/communication.md#tolerance-to-experimental-error)

## Verification

Run `python applications/h33_scaling.py` from the repository root. It checks all eight H33 planes and the logical Pauli
readout symbolically against the graph Gram matrix, exhausts the local games at $N=2,3$, checks the norm used for the
quantum upper bound, and verifies the exact Fourier support on every $2\times2$ grid instance. It also checks the H33
completion weights and the optimal bit lengths for the first three copies. As a separate numerical check, it computes all
two-site outcome probabilities in the stored canonical and balanced laboratory bases and verifies their sign correlations to
$10^{-12}$. The analytic proofs give the statements at all sizes. Run `python H33/communication.py` to check the one-copy
protocol and its canonical individual completion allocations. [Scaling verifier](h33_scaling.py) ·
[One-copy verifier](../H33/communication.py)

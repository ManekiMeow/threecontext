# The spectrum of one pair of contexts

Use the reduced projections $A,B$ off the state. Write $n$ for the
smaller rank and $\lambda_1,\dots,\lambda_n$ for the squared principal
cosines, including zeros. The first four moments
$$
m_j=\sum_i\lambda_i^j,\quad m_0=n,\quad
m_j=\operatorname{tr}((AB)^j)\quad(j=1,2,3)
$$
are available in [the projection words](JOINT_SPECTRAL.md). For $j>0$
take the full alternating trace of length $2j$ and subtract one. These
are real also over the complex field. Average over orders of the
specified sizes. For $(10,10,c)$ with $c\ne10$ both orders of the
two tens have the same spectrum, without any symmetry assumption.

## A dispersion bound for the two tens

Suppose a positive $(10,10,11)$ realization over either field in any
dimension has a maximal triangle-free extension with all six degrees
in $\{3,4\}$. For the two tens,
$$
\boxed{M=\sum_{i=1}^9(\lambda_i-1/4)^2<23/80.}
$$
In particular $\lambda_i<1/4+\sqrt{23/80}<79/100$ for every $i$.
The bound would fail in the rank and triple-trace relaxation alone.
For example, use the same pair of rank-one projections at cosine
$1/2$ on eight mutually perpendicular planes and take the third
projection along the normalized difference on each plane. Add one
common line to the first two projections, orthogonal to the range
of the third, and complete the third rank with two unused lines.
The reduced triple trace is $8(-1/8)=-1$ but $M=9/16$.

Run the integer checker in [joint_cert.py](joint_cert.py), including
the prerequisites before case `disp`. Use the same model as for the
[eighth certificate](JOINT.md#the-difference-is-at-least-five)
before imposing its final inequality. Append
$5(16m_2-8m_1+9)-23\ge0$. The
[certificate](joint_disp.json.gz) gives, with 13,376 variables and
2,723 PSD blocks,
$$
0\le-2055127816805187172129086+1113777574790606422845950<0.
$$
Only the integer combination matters. The optimization and polishing
both ended with numerical errors.

## Using an individual spectral bound

In [joint_angles.py](joint_angles.py) `apply` adds the [unrestricted
two-tens inequalities](Q_UPPER.md), including the compressed norm and
fourth-moment bounds. The option `low=True` requires an event with
degree at most two between the tens.

Suppose $\lambda_i\le r$ for the specified pair in every sampled
order. Use `localize` with the numerator and denominator of $r$.
This adds the PSD matrix with entries $r m_{i+j}-m_{i+j+1}$ for
$i,j=0,1$ by summing the outer products of $(1,\lambda)$ with
weight $r-\lambda$. Also $rA-ABA$ is PSD, and likewise in the
opposite order. For a root event $g$ of any class in any of the
three contexts, test this operator on $g$ and the projections of $g$
onto the other full contexts. Omit a vector that duplicates another
after projection onto $A$. With full projections the required
operator is $r P_A-P_AP_BP_A+(1-r)\psi\psi^*$, which explains the
state term in the code. Average the Grams after inserting the root
degree indicators. Only words through length five are needed.

Conversely, if every sampled pair has some $\lambda\ge l$, one may
subtract **one whole term** from its four moments. Use `lower_atom`
with the numerator and denominator of $l$. The selected term has
moments $(1,u,v,w)$ after averaging. The others have moments
$(m_0-1,m_1-u,m_2-v,m_3-w)$. For the former test the outer products
of $(1,\lambda)$ with weights $\lambda-l$ and $1-\lambda$. For
the latter use $\lambda$ and $1-\lambda$. The three added variables
lie in $[0,1]$. These tests retain necessary inequalities after
averaging, with no assertion that a continuous relaxation recovers
an integral set of eigenvalues.

Run `python3 -B -S control_angles.py` for the two moment tests. On
H33 the point-line pair has eight squared cosines $1/4$, by the
[nine-event identity](../audit30/input/inputs.md). The two split
controls add only zero cosines on this pair. Neither the two-tens
hypothesis nor its numerical cutoffs are imposed on these controls.

## Additional global bounds in the same moment coordinates

Use [joint_limits.apply(s)](joint_limits.py) after the spectral
conditions at $(10,10,c)$, $c\ne10$. No new variables are needed.
The following inequalities average over both orders of the tens.

* For two distinct rows with degrees $k,l$ toward the other ten
  and intersection $h$, the sign inner product is $10-2k-2l+4h$.
  Thus 90 times the mean of its square is precisely the
  [sign Gram defect](TT_SIGN_DESIGN.md). The default imposes the
  full lower bound 192. With `sign_gap=False` use only that a sum of
  squares is nonnegative, so no sign classification is required.
* Write $D=d^2=m_1-4+4\operatorname{tr}(ACBC)$ on the state
  complement. The [reflected planes](Q_REFLECTED.md) give
  $Q\ge18+2D$, $22-Q\ge 2d_0$ and
  $(1+d_0)(22-Q)\ge2D+2d_0$. Use $d_0=117/1000$ generally or
  $206/1000$ only with a known low event between the tens.
  The optional principal tests use
  [the strict upper bound](TT_PRINCIPAL_SHARP.md) on the cosine,
  since $(4999/5000)^2<9997/10000$.
* For every mark in a ten let $t_i=10p_i$. Use the
  [lower bound](TT_HIGH_STRICT.md) $9000t_i\ge2431$ alone and
  multiplied by $t_j$ and by the slack in the partner's
  [upper cap](JOINT.md#frame-moments). Use the same product at
  the root with its own cap. Apply the floor summed over each
  displayed cell in a ten. For two distinct marks of an eleven,
  use $9000(t_i+t_j)\ge2431$. All products are taken inside
  the profile indicator before averaging.

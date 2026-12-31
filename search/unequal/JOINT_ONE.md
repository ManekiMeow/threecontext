# Joint test when the only six starts in the eleven

**Update.** The [local proof](SIX_ORIGIN.md) now excludes this entire direction independently of the joint test.

[Constructor](joint_one.py) · [Proposal](joint_high_solve.py) · [Checker](joint_six.py)

Assume a positive $(10,10,11)$ realization over either field and
a maximal triangle-free extension with all directed degrees at
least three. In this test assume also that both tens have maximum
directed degree five. By [Theorem 1.19](JOINT_FIVE.md#exclusion-of-degrees-three-through-five),
[the upper bound](SEVEN_SHADOW.md) and [uniqueness](SIX_INTO_TENS.md),
exactly one event has a six. It belongs to the eleven.

By the [exclusion of a second six](SIX_MEET.md), this now covers
every minimum-three case with a six starting in the eleven.

Start with the [list model](SIX_PROFILES.md#joint-test-on-the-reduced-tables)
and use the [sparse projection basis](JOINT_SECTORS.md). Apply the
[rim restrictions](SIX_RIM.md), remove all pairs where either ten
has a six and impose [the bound on the common position](SEVEN_LABELS.md).
In an ordered pair starting at the six, the common position is a
nonneighbor in the target ten with three shared neighbors in the
other ten. Its degree into the other ten must be at most four.
After [degree availability](joint_catalog.py) this gives 2,596 ordered
profiles, or 1,005 up to symmetry.

Add two sets of conditions.

* Let $N$ count events in the eleven attaining a six in either
  direction. Multiply $N-1=0$ by each available
  [root mark](JOINT_FIVE_MARKS.md), using the event itself and the
  other ten events when the root belongs to the eleven. When it
  belongs to a ten, draw the partner from all eleven events.
  The equality is true before the physical tens are interchanged.
  It does not fix a distinguished orientation after averaging.
* Use the [partially centered reciprocal label matrices](JOINT_DUAL_LABELS.md)
  on hits and misses at all ordered sizes and degree classes. Set
  $p=q=1$ in the label scaling and group the partner columns without
  the optional refinement.

There are 36,730 coordinates, 12,051 equations, 57,672 proposal
inequalities and 6,303 matrix blocks. The verifier uses 63,842
inequalities after adding the interval rows. The solver drops 36
entries in provably zero matrix rows for its proposal.

```sh
python3 -B -S joint_six.py --only-eleven
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --only-eleven --threads 3 --sdp-seconds 4960 --save one.npz --out one.json.gz
python3 -B joint_trial.py only-eleven one.npz
python3 -B joint_label_trial.py only-eleven one.npz
```

Use fresh filenames. If the certificate is written, verify with
`python3 -B -S joint_six.py --only-eleven --file one.json.gz --compare`.
A saved numerical proposal alone gives no exclusion.

## Outcome on 31 December

The narrower solve reached its time limit after 32 iterations and
5,122 seconds of solver time. The limit is checked between iterations.
Peak sampled process RSS was 7,996,948 KiB. The reported primal and dual
shifts were about $0.00022001$ and $0.00021336$, with relative residuals
$4.45\cdot 10^{-6}$ and $5.51\cdot 10^{-4}$. After polishing, integer
rounding and charging the residuals, the upper bound in units of
$2^{-50}$ was **positive**,
$9830750997454711348891886480362405177699$. The verifier rejected it.

The saved iterate is also unsuitable as a feasible point. With the
additional column refinement and taking the smallest eigenvalue over
label scales $(1,1),(2,1),(1,2)$, 28 of 28 hit families and 27 of 28
miss families fell below $-10^{-5}$, both with and without partial
centering. These diagnostics say nothing decisive about feasibility
of the original relaxation. The [local proof](SIX_ORIGIN.md) uses
neither this solve nor its diagnostics. The run used a development
driver whose generated linear and matrix forms were compared with
the published constructor before interpreting the output.

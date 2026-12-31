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

# H33: quantum realizations

H33 is the 33-vertex three-context GHZ graph built from the affine plane AG(2,3) (RESULTS.md §1.7). It has no
standard name: it is not Perkel or any other named graph, so this folder uses the repository's own name.

* **A**: the 9 points of AG(2,3) = Z3², labelled `A:xy`.
* **B**, **C**: two copies of its 12 lines, labelled `B:…` and `C:…` by their three points (e.g. `B:001020`).
* Edges (non-orthogonal pairs): a point and a line are adjacent if the point lies on the line; a B-line and a
  C-line are adjacent if they are distinct and parallel.

The realization is unique up to unitaries (RESULTS.md Theorem 5) and lives in R^20.

## Convention (as in `Perkel/`)

* The state is **ψ = (1,…,1, 0,…,0)/3**, with nine ones.
* **Context A is the identity basis.** Its events are e₁…e₉, which have probability 1/9 each, and e₁₀…e₂₀
  complete the basis with probability 0.
* B and C are orthonormal bases of R^20. Rows 0–11 are the line events, with probability 1/12 each. Rows 12–19
  complete the basis and have probability 0.

## Files

| file | contents |
|---|---|
| `H33.npz` | The realization built the Perkel way: Cholesky of the Gram matrix (A first, so A = e₁…e₉), then Gram–Schmidt completion with e₁, e₂, …. Its L∞ norm is √3/2 ≈ 0.866. |
| `H33_alt.npz` | The realization with the smallest L∞ norm found by `min_linf.py` (see below). |
| `h33.py` | Builds the graph and `H33.npz`, and provides `verify`, `load` and `save`. Run `python3 H33/h33.py`. |
| `min_linf.py` | Searches for the realization with the smallest L∞ norm and writes `H33_alt.npz`. |
| `min_linf.log` | Output of the run that produced `H33_alt.npz`. |
| `H33_alt_balanced.npz` | `H33_alt.npz` with its free signs chosen for the AC-coupled modulators. This is the file the FPGA loads. ψ′ = (1,−1,1,−1,−1,−1,1,1,1,0,…,0)/3, A is still exactly the identity, and the probabilities and L∞ are unchanged. It adds the arrays `coordinate_signs` and `row_signs`. |
| `dc_balance.py`, `dc_balance.log` | Writes `H33_alt_balanced.npz` by exhaustive sign searches (see `fpga-design.md` §2b). Run `python3 H33/dc_balance.py`. |
| `fpga-design.md` | Design notes for the Red Pitaya experiment: homodyne, FPGA, intensity modulators, SNSPD. |
| `fpga/` | Verilog, Python driver, testbenches and Vivado build scripts for the Red Pitaya, the hardware test, the NCHV test on the loopback, and the click tagger with its stream to a workstation (see `fpga/README.md`). |
| `sideband_sim.py`, `sideband_sim.log` | Simulation of channel 1 on a 25 MHz subcarrier against the present pulse scheme (`fpga-design.md` §3e). Run `python3 H33/sideband_sim.py`. |
| `TODO.md` | Open items after the hardware test. |

Both `.npz` files have the same arrays, all real float64 and stored as row vectors:

| array | shape | meaning |
|---|---|---|
| `state` | (20,) | ψ |
| `bases` | (3, 20, 20) | `bases[k, j]` is basis vector j of context k (0 = A, 1 = B, 2 = C) |
| `projectors` | (3, 20, 20, 20) | `projectors[k, j]` = \|bases[k, j]⟩⟨bases[k, j]\| |
| `n_events` | (3,) | `[9, 12, 12]`: the first n_k rows of each basis are graph events |
| `labels` | (33,) | event labels in the order A, B, C |
| `gram` | (33, 33) | ⟨g_u\|g_v⟩ of the stored event vectors |
| `adjacency` | (33, 33) | H33 (1 = non-orthogonal) |
| `linf`, `linf_events`, `lower_bound` | scalars | `H33_alt.npz` only, see below |

```python
import numpy as np
z = np.load("H33/H33_alt.npz")
psi, bases = z["state"], z["bases"]
probs = (bases @ psi) ** 2          # (3, 20): 1/9 on A events, 1/12 on B, C events, 0 on completions
```

`h33.verify(state, bases)` checks all of the following. Pass `signed_state=True` for `H33_alt_balanced.npz`, whose ψ has
mixed signs.

* ψ has the stated form and A is the identity;
* every basis is orthonormal;
* the |Gram| matrix of the 33 events is the exact one, so the orthogonality graph is H33;
* the Born probabilities are as stated.

## Why the smallest L∞ norm: the experiment

The planned test of H33 works as follows:

1. The state is written as **pulsed light** with an intensity modulator, as nine pulses of equal amplitude in
   twenty time bins.
2. The interferometer is simulated: the pulses are **homodyne detected**, and an **FPGA** multiplies the
   amplitudes by the matrix of the measured context.
3. The FPGA's output voltages carve new pulses with the intensity modulator, and these go to **SNSPDs**.

Only an intensity modulator is available, so every amplitude is **real**, with sign. All realizations here are real
for that reason.

For context k the FPGA applies U_k = `bases[k]`, so output j has amplitude ⟨b_j|ψ⟩ and is click-probability
|⟨b_j|ψ⟩|². Context A is the identity, so for A the pulses simply pass through. The coefficients of U_B and U_C
must fit the FPGA's fixed-point range. **The smaller their largest |entry|, the more of that range each
coefficient uses.** That is why we minimize L∞.

## Smallest L∞ norm

**What is free.** Once ψ and the A basis are fixed, the remaining freedom is:

* an orthogonal Q ∈ O(11) acting on coordinates 10–20, which fixes e₁…e₉ and therefore ψ and A;
* for each of B and C, an orthogonal R ∈ O(8) that mixes its 8 zero-probability completion vectors.

By uniqueness of the realization, every realization in this convention has this form. Sign flips of event vectors
change neither the rays nor any |entry|.

**Objective.** The largest |entry| over the B and C bases, including their completion vectors. A is the identity,
so its own L∞ norm is 1 whatever is chosen.

**Lower bound.** Each line vector has ⟨e_a|g_b⟩ = 1/√12 for the three points a on b, whatever Q and R are. So
**L∞ ≥ 1/√12 ≈ 0.288675**.

**Method.** `min_linf.py` works in two stages:

1. From many Haar-random starting points (Q, R_B, R_C), it minimizes the smooth surrogate (1/p) log Σ|x|^p with
   L-BFGS over Cayley coordinates, raising p from 4 to 256.
2. It polishes every start on the exact maximum by sequential linear programming with a trust region. Each step is
   a Cayley rotation, so orthogonality is exact.

**Result (`python3 H33/min_linf.py --starts 64`, about 21 min on 4 cores; see `min_linf.log`).**
**L∞ = 0.351236388** in `H33_alt.npz`. The event rows alone reach 0.351236387, so the event rows and the
completion rows are almost equally tight.

* After polishing, the 64 starts end at three values:

  | L∞ | starts |
  |---|---|
  | 0.351236 | 1 |
  | 0.353051 | 62 |
  | 0.353379 | 1 |

  Each value is a local minimum of the exact max: the trust-region LP cannot improve it.
* Because one start in 64 found a lower basin, more starts (`--starts`, `--seed`) may find lower values still.
* Global optimality is **not certified**. The only proven lower bound is 1/√12 ≈ 0.288675, a gap of 0.063.

Compared with the Cholesky realization in `H33.npz` (L∞ = √3/2 ≈ 0.866), the coefficients of U_B and U_C use
about 2.5 times more of a fixed-point range.

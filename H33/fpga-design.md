# H33 on a Red Pitaya: design notes

This file records how I understand the experiment. Items marked **(?)** are assumptions waiting for your
confirmation; the numbered questions are at the end.

## 1. What the experiment does

The interferometer is *simulated*: it is measured by homodyne detection, multiplied in an FPGA, and re-emitted.

```
 laser ─▶ IM1 ──(state / test vector, 20 time bins)──▶ homodyne ─▶ IN1
           ▲                                                         │
          OUT1                                    integrate each bin, then a = (a_1..a_20)
           │                                                         │
           │        Red Pitaya STEMlab 125-14 Gen 1 (Zynq 7010)      ▼
           └──── prep vector v ◀── Python ──▶ matrix U_k ──▶  y = U_k a
                                                                     │
 laser ─▶ IM2 ◀──────────────────── OUT2 (20 output bins) ◀──────────┘
           └──▶ attenuator ─▶ SNSPD (click probability in bin j ∝ y_j²)
 trigger / clock ─▶ DIO0_P (E1)         IN2: idle for now
```

* **Preparation (OUT1 → IM1).** OUT1 drives IM1 with one 20-bin pulse train per frame. The train is either
  * the state ψ = (1,…,1,0,…,0)/3, or
  * any basis vector b of a context, to check orthogonality. Preparing b and measuring context l should give
    |⟨b′|b⟩|², which is zero exactly on the non-edges of H33.

  Homodyne detection sees the **sign** of each amplitude, so IM1 has to make signed real fields. That means
  biasing it at null and driving it on both sides, where the field is ∝ sin(πV/2V_π). **(?)**
* **Measurement (IN1).** The homodyne signal is integrated over each time bin to give a real amplitude a_i,
  including its sign. This needs the LO phase locked to the signal; I assume that is done optically, outside the
  Red Pitaya. **(?)**
* **Interferometer (FPGA).** The FPGA computes y = U_k a, where U_k is the real 20×20 matrix of context k
  (`bases[k]` in `H33_alt.npz`). For A it is the identity.
* **Output (OUT2 → IM2 → SNSPD).** The SNSPD sees only intensity, so the sign of y_j does not matter on this side.
  IM2 can be driven for intensity ∝ y_j² through a calibrated look-up table, with no null bias needed. **(?)**

## 2. Timing (my reading of "25 MHz" and "1 MHz")

The Red Pitaya samples at 125 MS/s, so one sample is 8 ns. The two rates divide evenly into that clock:

| unit | length | samples | contents |
|---|---|---|---|
| time bin ("basis switch", 25 MHz) | 40 ns | 5 | one vector component e_i |
| frame (repetition rate, 1 MHz) | 1 µs | 125 | 25 bins: components 1–20, then 5 empty bins (200 ns guard) |

**(?)** I read "25 MHz switch between basis" as **the time-bin rate**: component i of the vector sits in bin i. I am
*not* reading it as switching the measurement context at 25 MHz.

* **Pulse shape.** A 40 ns bin is 5 DAC samples. A pulse of about 2–3 samples (16–24 ns) with guard samples on
  both sides suits the 50–60 MHz analog bandwidth. The shape is programmable as a 5-sample template.
* **Input integration.** The FPGA takes a weighted sum of the 5 ADC samples in each bin (a programmable matched
  filter), with a programmable delay so that bins line up with the optical path.
* **Latency.** Every output y_j depends on all 20 inputs, so output frame n can start only after input bin 20 of
  frame n has arrived.
  * The plan is a **fixed one-frame latency**: input frame n plays out on OUT2 during frame n+1, at a
    programmable offset.
  * The input and output channels are separate, so the 1 MHz rate is sustained with no dead time.
  * The computation itself takes well under 1 µs (§3).
* **Trigger.** A 3.3 V frame trigger on **DIO0_P (connector E1)** starts each frame. See question 1 about the
  clock.

## 3. FPGA data path

| block | implementation |
|---|---|
| bin integrator | 5-tap weighted sum per bin, with a programmable delay |
| matrix multiply | streaming: as each a_i arrives, 20 multiply-accumulators add U[j,i]·a_i into y_j. That is 20 DSP48 slices, out of 80 on the Zynq 7010. |
| matrix storage | the 3 contexts (or any user matrix) as fixed-point coefficients in block RAM; switch context by register, effective from the next frame |
| prep generator | stores ψ and all 60 basis vectors (or any user vector) and plays the selected one on OUT1 with the pulse template |
| output generator | y_j → (optional look-up table, e.g. y² → IM2 drive) → pulse template on OUT2 |
| diagnostics | a ring buffer of a and y for the last N frames, readable from Python; per-bin statistics |

**Fixed-point and where L∞ matters.**

* The DSP48 multiplier takes 18-bit coefficients. Scaling U_k so that its largest |entry| is full scale gives
  coefficient steps of 2⁻¹⁷ L∞. With L∞ = 0.351 instead of 0.866, those steps are 2.5 times finer (about
  1.3 bits).
* At 18 bits the coefficients will not limit precision anyway. The 14-bit ADC and DAC will, and so will homodyne
  noise.
* L∞ matters more for **OUT1 when it prepares basis vectors**. That vector's largest |entry| sets the DAC's full
  scale, and flatter vectors keep the small entries above the DAC and IM noise floor.
* For the zero-probability outputs, the main limit is probably **IM2's extinction ratio**, not the arithmetic: a
  "0" output still lets through about 1/ER of the light.

## 4. Python interface

Python on the Red Pitaya's ARM processor writes FPGA registers and block RAM through `/dev/mem`. Optionally, a
thin client on the lab PC talks to it over the network. **(?)**

```python
rp = H33Pitaya()                        # loads the bitstream, maps the registers
rp.load_realization("H33/H33_alt.npz")  # writes U_A, U_B, U_C and all prep vectors to BRAM
rp.prepare("psi")                       # or rp.prepare(("B", 3)) = basis vector 3 of context B, or rp.prepare(vec)
rp.interferometer("C")                  # or "A", "B", or any 20x20 matrix
rp.set_timing(bin_delay=..., out_offset=..., template_in=[...], template_out=[...])
rp.set_output_lut(...)                  # IM2 calibration (and IM1 arcsin predistortion)
rp.start(); a, y = rp.capture(frames=1000); rp.stop()
```

## 5. Hardware facts

These are from Red Pitaya's documentation; check them against your board.

* Zynq 7010 SoC: dual-core ARM A9 and an FPGA with 80 DSP48E1 slices.
* **IN1, IN2**: 14-bit, 125 MS/s, about DC–50/60 MHz. The jumper selects ±1 V (LV) or ±20 V (HV). Inputs are high
  impedance (1 MΩ), so a 50 Ω homodyne output needs external termination.
* **OUT1, OUT2**: 14-bit, 125 MS/s, about ±1 V. The 50 Ω source gives about ±0.5 V into 50 Ω, so the IMs need RF
  drivers to reach a useful fraction of V_π.
* **E1**: 3.3 V digital I/O. **DIO0_P is the external trigger input.** The other DIO pins can output markers,
  for example a frame sync for the SNSPD time tagger.
* **Sample clock**: an on-board 125 MHz oscillator. **A standard Gen 1 board cannot take an external ADC/DAC
  clock.** That needs the (discontinued) external-clock variant, an LVDS input enabled by moving two resistors.

## 6. Questions

1. **Clock.** Should the external signal on DIO0_P be only a **1 MHz frame trigger**, with the Red Pitaya's own
   125 MHz clock doing the sampling? Then each frame starts with up to ±8 ns of jitter against the trigger, unless
   the trigger itself comes from the Red Pitaya. Alternatively, is your board the external-clock variant, or should
   the **Red Pitaya be the master** and send the 1 MHz clock and trigger to the laser, pulse generator and time
   tagger? I would suggest making the Red Pitaya the master.
2. **25 MHz.** Is "25 MHz" the time-bin rate, giving 20 data bins plus 5 empty bins per 1 µs frame (§2)?
3. **Optics.** Is IM1 biased at null to give signed amplitudes? Who locks the homodyne LO phase? Do IM1 and IM2
   use the same laser? What are the V_π values and drivers of both IMs?
4. **Output encoding.** Should OUT2 drive IM2 for intensity ∝ y_j² (signs dropped, since the SNSPD only counts),
   or for signed field ∝ y_j? The second matters if the output light is ever interfered.
5. **Photon level.** Is the light bright at the homodyne (classical amplitudes, high SNR) and attenuated to below
   one photon per frame before the SNSPD? That fixes the IN1 gain and range and what the SNSPD statistics mean.
6. **Completion rows.** Should OUT2 play all 20 outputs, including the 8 completion bins of B and C that should
   stay dark? Or only the 12 event bins (or 9 for A)? This decides the objective of `min_linf.py` (see the
   README).
7. **Context switching.** Is one fixed context per run enough, switched from Python? Or should the context change
   frame by frame, for example A, B, C cycling at 1 MHz, so that drift is shared between contexts?
8. **Software.** Which Red Pitaya OS and Vivado version, and is Verilog fine? Should Python run on the board, on
   a PC, or both? Do you have a time tagger, and which, for the SNSPD sync?
9. **Calibration modes.** Should I include pass-through (y = a), a DAC test pattern and a capture-only mode? I plan
   to include all three.

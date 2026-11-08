# H33 on a Red Pitaya: design notes

This file records how I understand the experiment. Items marked **(?)** are assumptions waiting for your
confirmation; the numbered questions are at the end.

**Decided (8 Nov):**

* The understanding below is confirmed, apart from the items listed here.
* **Clock.** The board is modified to take an external sample clock. A 10 MHz lab reference is multiplied by a PLL
  and sent to the board's ADC/DAC clock input, so the converters and the FPGA logic are locked to the lab
  reference. (Question 1 checks the frequency.)
* **OUT2.** OUT2 plays **all 20 bins** of every context, including the 8 completion bins of B and C that should be
  dark. Each bin carries its **signed amplitude y_j**, so IM2 works like IM1, with a null bias and signed fields.
  The photon counts are normalized afterwards over all 20 bins. This matches the full-basis objective of
  `min_linf.py`.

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
* **Output (OUT2 → IM2 → SNSPD).** OUT2 plays the signed amplitude y_j in every one of the 20 bins, including the
  completion bins. IM2 is biased at null like IM1, so the click probability in bin j is ∝ y_j². The counts are
  normalized over the 20 bins.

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
* **Clock and trigger.**
  * The ADC/DAC clock comes from the external PLL, locked to the 10 MHz lab reference. The FPGA logic runs on the
    clock the ADC sends back, so every sample is locked to the lab.
  * A 3.3 V frame trigger on **DIO0_P (connector E1)** sets the frame phase. The FPGA aligns it to the next sample
    edge, so there is no ±8 ns jitter, provided the trigger is also derived from the 10 MHz reference.
  * The timing is written in samples: 5 per bin and 125 per frame. That keeps it correct at any clock frequency,
    but the 40 ns / 1 µs figures need a 125 MHz sample clock (question 1).

## 3. FPGA data path

| block | implementation |
|---|---|
| bin integrator | 5-tap weighted sum per bin, with a programmable delay |
| matrix multiply | streaming: as each a_i arrives, 20 multiply-accumulators add U[j,i]·a_i into y_j. That is 20 DSP48 slices, out of 80 on the Zynq 7010. |
| matrix storage | the 3 contexts (or any user matrix) as fixed-point coefficients in block RAM; switch context by register, effective from the next frame |
| prep generator | stores ψ and all 60 basis vectors (or any user vector) and plays the selected one on OUT1 with the pulse template |
| output generator | y_j (signed, all 20 bins) → look-up table (arcsin predistortion of IM2) → pulse template on OUT2 |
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
* OUT2 plays signed y_j in all 20 bins, so its full scale is set by the largest |y_j|. That is an overlap with
  the prepared vector, at most 1, and for ψ the events give 1/√12 and the completions give 0. So OUT2's range is
  set by the probabilities, not by U.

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
* **Sample clock**: an on-board 125 MHz oscillator. A standard Gen 1 board cannot take an external ADC/DAC
  clock; that needs the (discontinued) external-clock variant, an LVDS input enabled by moving two resistors.
  **Your board is modified this way** and is fed from a PLL locked to 10 MHz. Red Pitaya's documentation gives the
  external clock as LVDS between 1 and 125 MHz, and with external clock selected the board needs the clock present
  to boot.

## 6. Questions

Answered on 8 Nov: the clock source (external PLL from 10 MHz), the OUT2 encoding (signed y_j) and the completion
rows (all 20 bins on OUT2). The rest are still open.

1. **Clock frequency.** You wrote that the PLL turns 10 MHz into **12.5 MHz**. If the ADC and DAC really run at
   12.5 MS/s, one sample is 80 ns, and 25 MHz bins (40 ns) cannot be made. A 1 µs frame would be only 12.5
   samples. I assume you meant **125 MHz** (10 MHz × 25/2). Can you confirm? If it really is 12.5 MHz, the bin and
   frame rates need to change.
2. **Trigger source.** Is the DIO0_P frame trigger also derived from the 10 MHz reference? Then frames are locked
   to samples with no jitter. Alternatively, should the Red Pitaya generate the 1 MHz frame internally from its
   clock and output a sync on a DIO pin?
3. **Optics.** Who locks the homodyne LO phase? Do IM1 and IM2 use the same laser? What are the V_π values and RF
   drivers of both IMs?
4. **Photon level.** Is the light bright at the homodyne (classical amplitudes, high SNR) and attenuated to below
   one photon per frame before the SNSPD? That fixes the IN1 gain and range and what the SNSPD statistics mean.
5. **Context switching.** Is one fixed context per run enough, switched from Python? Or should the context change
   frame by frame, for example A, B, C cycling at 1 MHz, so that drift is shared between contexts?
6. **Software.** Which Red Pitaya OS and Vivado version, and is Verilog fine? Should Python run on the board, on
   a PC, or both? Which time tagger records the SNSPD clicks?
7. **Calibration modes.** Should I include pass-through (y = a), a DAC test pattern and a capture-only mode? I plan
   to include all three.

# H33 on a Red Pitaya: design notes

This file records how I understand the experiment. Items marked **(?)** are assumptions waiting for your
confirmation; the numbered questions are at the end.

**Decided (8 Nov):**

* The understanding below is confirmed, apart from the items listed here.
* **Clock.** The board is modified to take an external sample clock. A PLL locks a **125 MHz** clock to the 10 MHz
  lab reference and sends it to the board's ADC/DAC clock input, so the converters and the FPGA logic are locked
  to the lab reference. A sample is 8 ns, a bin 5 samples (40 ns) and a frame 125 samples (1 µs).
* **OUT2.** OUT2 plays **all 20 bins** of every context, including the 8 completion bins of B and C that should be
  dark. Each bin carries its **signed amplitude y_j**, so IM2 works like IM1, with a null bias and signed fields.
  The photon counts are normalized afterwards over all 20 bins. This matches the full-basis objective of
  `min_linf.py`.
* **Timing master.** The Red Pitaya generates the 1 MHz frame from its 125 MHz clock and outputs a **1 MHz sync
  on DIO1_P** for the rest of the lab, such as the SNSPD time tagger.
* **Hold on DIO0_P.** While DIO0_P is high, OUT1, OUT2 and DIO1_P are zero and nothing is computed (§3).
* **Optics.** IM1 and IM2 are fed by the **same laser**. An **external servo** locks the homodyne LO phase, so the
  Red Pitaya does no phase locking.
* **Photon level.** The light is **bright at the homodyne**, so the amplitudes a_i are classical with high SNR. It
  is attenuated to **single-photon level at the SNSPD**.
* **Context switching.** The context is chosen through the Python API, and a change takes effect from the next
  frame. The FPGA does not switch contexts by itself.
* **Hold details (§2a)** are confirmed as proposed: immediate hold, an unconnected pin means run, a software hold
  OR'ed with DIO0_P, and a fresh frame 0 on release.
* **IM drive.** V_π = 3 V into 50 Ω, driven **directly from OUT1 and OUT2 with no RF amplifier** (§3a).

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
 125 MHz clock (PLL from 10 MHz) ─▶ ext. clock in     DIO0_P (E1) ◀─ hold     DIO1_P (E1) ─▶ 1 MHz sync
 IN2: idle for now
```

* **Preparation (OUT1 → IM1).** OUT1 drives IM1 with one 20-bin pulse train per frame. The train is either
  * the state ψ = (1,…,1,0,…,0)/3, or
  * any basis vector b of a context, to check orthogonality. Preparing b and measuring context l should give
    |⟨b′|b⟩|², which is zero exactly on the non-edges of H33.

  Homodyne detection sees the **sign** of each amplitude, so IM1 has to make signed real fields. That means
  biasing it at null and driving it on both sides, where the field is ∝ sin(πV/2V_π).
* **Measurement (IN1).** The homodyne signal is integrated over each time bin to give a real amplitude a_i,
  including its sign. An external servo locks the LO phase to the signal (both come from the same laser).
* **Interferometer (FPGA).** The FPGA computes y = U_k a, where U_k is the real 20×20 matrix of context k
  (`bases[k]` in `H33_alt.npz`). For A it is the identity.
* **Output (OUT2 → IM2 → SNSPD).** OUT2 plays the signed amplitude y_j in every one of the 20 bins, including the
  completion bins. IM2 is biased at null like IM1, so the click probability in bin j is ∝ y_j². The counts are
  normalized over the 20 bins.

## 2. Timing

The Red Pitaya samples at 125 MS/s, so one sample is 8 ns. The two rates divide evenly into that clock:

| unit | length | samples | contents |
|---|---|---|---|
| time bin ("basis switch", 25 MHz) | 40 ns | 5 | one vector component e_i |
| frame (repetition rate, 1 MHz) | 1 µs | 125 | 25 bins: components 1–20, then 5 empty bins (200 ns guard) |

"25 MHz switch between basis" is the **time-bin rate**: component i of the vector sits in bin i. The measurement
context is switched from Python, not at 25 MHz.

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
* **Clock and sync.**
  * The ADC/DAC clock comes from the external PLL, locked to the 10 MHz lab reference. The FPGA logic runs on the
    clock the ADC sends back, so every sample is locked to the lab.
  * The FPGA counts 125 samples per frame. It outputs the **1 MHz sync on DIO1_P** (3.3 V): high for a
    programmable number of samples at a programmable offset in the frame, by default 8 samples (64 ns) starting at
    bin 1 of OUT1. The sync is derived from the same clock, so it has no jitter relative to the pulses.
  * The timing is written in samples: 5 per bin and 125 per frame. At 125 MHz that is 40 ns per bin and 1 µs per
    frame.

## 2a. Hold (DIO0_P)

DIO0_P (connector E1, 3.3 V) is a **hold input**.

**While DIO0_P is high:**

* OUT1 and OUT2 output **0**, the DAC's zero code. With IM1 and IM2 biased at null, that means no light.
* **DIO1_P is held low**, so no syncs are sent.
* **Nothing is computed.** The frame counter stops, the ADC samples are ignored, and the bin integrator and the
  multiply-accumulators are cleared. Diagnostic capture skips the held time, and any frame cut short by the hold is
  thrown away. **(?)**
* The configuration is kept: the prep vector, the context, the timing and the look-up tables. Python can still
  change them during the hold.

**On release (DIO0_P goes low):**

* A **new frame 0** starts on the next clock edge after the synchronizer. OUT1 plays the prep vector, and DIO1_P
  sends its sync again.
* OUT2 stays at 0 for the first frame after release, because nothing has been computed yet. Its first output is
  the result of the first full input frame, so **OUT2 never plays a frame that was interrupted**.

**Timing and reading it back.**

* DIO0_P passes through a 2-flip-flop synchronizer. The outputs go to zero about 3 clock cycles plus the DAC
  pipeline after the rising edge, roughly 30–50 ns, to be measured.
* By default hold acts **immediately**, even mid-frame. **(?)**
* Python can read the hold state, count the hold events, and **force a hold by register**. The software hold is
  OR'ed with DIO0_P. **(?)**
* DIO0_P has a pull-down, so an unconnected pin means **run**. **(?)**

## 3. FPGA data path

| block | implementation |
|---|---|
| bin integrator | 5-tap weighted sum per bin, with a programmable delay |
| matrix multiply | streaming: as each a_i arrives, 20 multiply-accumulators add U[j,i]·a_i into y_j. That is 20 DSP48 slices, out of 80 on the Zynq 7010. |
| matrix storage | the 3 contexts (or any user matrix) as fixed-point coefficients in block RAM; switch context by register, effective from the next frame |
| prep generator | stores ψ and all 60 basis vectors (or any user vector) and plays the selected one on OUT1 with the pulse template |
| output generator | y_j (signed, all 20 bins) → look-up table (arcsin predistortion of IM2) → pulse template on OUT2 |
| frame / sync generator | 125-sample frame counter; DIO1_P sync pulse with programmable offset and width |
| hold logic | DIO0_P synchronizer, OR'ed with a software hold register; when active it zeroes OUT1, OUT2 and DIO1_P, stops the frame counter and clears the integrator and accumulators (§2a) |
| diagnostics | a ring buffer of a and y for the last N frames, readable from Python; per-bin statistics; hold status and a hold counter |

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

## 3c. Latency and throughput of the matrix multiply (estimate)

**How it runs.** The multiply **streams with the input**. Each bin is 5 cycles (40 ns). As soon as a_i is
integrated, 20 multiply-accumulators add U[j,i]·a_i into all twenty y_j in one cycle. Only the work after the
last bin, a_20, adds latency.

**Delay after the last input bin** (1 cycle = 8 ns; typical pipeline depths, to be confirmed by synthesis and a
loop-back measurement):

| step | cycles | ns |
|---|---|---|
| ADC pipeline + input registers | about 7–10 | 56–80 |
| bin integrator (5-tap weighted sum) | about 3–4 | 24–32 |
| **multiply-accumulate (last term)** | **about 4–6** | **32–48** |
| rounding, scaling, arcsin LUT | about 3 | 24 |
| output registers + DAC pipeline | about 3–5 | 24–40 |
| **total, IN1 to OUT2** | **about 20–28** | **160–220** |

* The FPGA's share, from a_20 to y ready, is about 10 cycles (~80 ns). Most of the rest is the converters.
* The ADC latency is the least certain figure, because the Gen 1 ADC part has not been confirmed.
* The homodyne cable and detector delay only shift the input bin alignment (`bin_delay`); they do not add to the
  multiply.

**Throughput is not a constraint.**

* The load is 1 MHz × 20×20 = 0.4 GMAC/s. Twenty DSP48 slices at 125 MHz give 2.5 GMAC/s, so they are 16%
  used, and four time-shared DSPs would also keep up.
* The frame rate is limited by the 20 input bins (800 ns), not by the multiply.

**It fits the frame plan.** The 5 empty bins (200 ns) at the end of each frame are about the same as the
160–220 ns from input to output. So OUT2 can start the output frame at the next frame boundary, aligned with OUT1's
frames (the one-frame latency of §2), with some margin.

## 3a. Driving the modulators without an amplifier

At null bias the transmitted field is E ∝ sin(πV/2V_π).

* OUT1 and OUT2 give about **±0.5 V into 50 Ω** (±1 V open circuit, 50 Ω source). With **V_π = 3 V**, full scale
  is a phase of x = π·0.5/6 ≈ 0.262 rad.
* **Almost linear.** sin x / x = 0.9886 at full scale, so the field is 1.1% low there. Probabilities are about
  2.3% low near the top and much less below it. The arcsin correction table (`set_output_lut`) removes this at
  no cost, so it stays in the design. With the table switched off, the drive is linear in the amplitude.
* **Light budget.** At full scale the intensity is sin²(0.262) ≈ 6.7% of the IM's peak transmission, about
  −12 dB. At the homodyne this lowers the signal amplitude, so it should be checked against the SNR. At the
  SNSPD it costs nothing, because the light is attenuated to single photons anyway.
* **DAC scaling.** The DAC's full scale is mapped to the largest |amplitude| the channel has to play: max |v_i|
  of the prepared vector on OUT1, max |y_j| on OUT2. The scaling can be set per frame type from Python.

## 3b. DIO pins to BNC

The DIO pins sit on connector **E1**, a 2×13 header with 2.54 mm pitch. Take DIO0_P, DIO1_P and GND to a small
breakout box with panel-mount BNCs: signal to the centre, GND to the shield. Check the pin numbers against the E1
pinout in Red Pitaya's documentation before wiring.

* **DIO1_P (sync out).** This is 3.3 V LVCMOS with only a few mA of drive, so it **cannot drive a 50 Ω-terminated
  input** to a proper logic level. Either:
  * set the receiving input (time tagger or counter) to high impedance and fit about **33 Ω in series** at the
    source, which makes a series-terminated line, or
  * fit a **line driver** on the breakout, for example a 74LVC1G125 or similar, powered from E1's 3.3 V, if the
    input must stay at 50 Ω. Even then, expect well under 3.3 V into 50 Ω and set the receiver's threshold to
    match, for example 0.5–1 V.
* **DIO0_P (hold in).** The maximum is **3.3 V + 0.55 V; the pin is not 5 V-tolerant.**
  * A 3.3 V source can connect directly.
  * A 5 V TTL source or a pulse generator set higher needs a 5 V-tolerant buffer on 3.3 V (for example a 74LVC1G17)
    or a level shifter.
  * A series resistor (about 1 kΩ) with clamp diodes to 3.3 V and GND is the minimum protection.
  * Terminate in 50 Ω only if the source expects a 50 Ω load. The internal pull-down keeps an open BNC at "run".
* Keep the cable from E1 to the box short and twist each signal with a ground wire, or use ribbon with alternating
  grounds. The sync edges are only a few ns.

## 4. Python interface

Python on the Red Pitaya's ARM processor writes FPGA registers and block RAM through `/dev/mem`. Optionally, a
thin client on the lab PC talks to it over the network. **(?)**

```python
rp = H33Pitaya()                        # loads the bitstream, maps the registers
rp.load_realization("H33/H33_alt.npz")  # writes U_A, U_B, U_C and all prep vectors to BRAM
rp.prepare("psi")                       # or rp.prepare(("B", 3)) = basis vector 3 of context B, or rp.prepare(vec)
rp.interferometer("C")                  # or "A", "B", or any 20x20 matrix; takes effect from the next frame
rp.set_timing(bin_delay=..., out_offset=..., template_in=[...], template_out=[...])
rp.set_output_lut(...)                  # IM2 calibration (and IM1 arcsin predistortion)
rp.set_sync(offset=0, width=8)          # DIO1_P sync pulse, in samples
rp.start(); a, y = rp.capture(frames=1000); rp.stop()
rp.hold_status()                        # DIO0_P level, software hold, number of hold events
rp.hold(True); rp.hold(False)           # software hold (OR'ed with DIO0_P)
```

## 5. Hardware facts

These are from Red Pitaya's documentation; check them against your board.

* Zynq 7010 SoC: dual-core ARM A9 and an FPGA with 80 DSP48E1 slices.
* **IN1, IN2**: 14-bit, 125 MS/s, about DC–50/60 MHz. The jumper selects ±1 V (LV) or ±20 V (HV). Inputs are high
  impedance (1 MΩ), so a 50 Ω homodyne output needs external termination.
* **OUT1, OUT2**: 14-bit, 125 MS/s, about ±1 V. The 50 Ω source gives about ±0.5 V into 50 Ω, which is ±V_π/6
  for these IMs (§3a).
* **E1**: 3.3 V digital I/O. DIO0_P is the default external trigger input; this design uses it as the **hold
  input** and **DIO1_P as the 1 MHz sync output**.
* **Sample clock**: an on-board 125 MHz oscillator. A standard Gen 1 board cannot take an external ADC/DAC
  clock; that needs the (discontinued) external-clock variant, an LVDS input enabled by moving two resistors.
  **Your board is modified this way** and is fed from a PLL locked to 10 MHz. Red Pitaya's documentation gives the
  external clock as LVDS between 1 and 125 MHz, and with external clock selected the board needs the clock present
  to boot.

## 6. Questions

**Answered on 8 Nov:**

* the clock: an external PLL locked to 10 MHz gives a 125 MHz sample clock;
* the OUT2 encoding: signed y_j in all 20 bins;
* the timing master: the Red Pitaya, with a 1 MHz sync on DIO1_P;
* the hold on DIO0_P;
* the optics: same laser, external LO servo;
* the photon level: bright at the homodyne, single photon at the SNSPD;
* context switching: through the Python API;
* the hold details (§2a), as proposed;
* the IM drive: V_π = 3 V, no amplifier (§3a).

**Still open:**

1. **Software.** Which Red Pitaya OS and Vivado version, and is Verilog fine? Should Python run on the board, on
   a PC, or both? Which time tagger records the SNSPD clicks?
2. **Calibration modes.** Should I include pass-through (y = a), a DAC test pattern and a capture-only mode? I plan
   to include all three.

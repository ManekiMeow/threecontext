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
* **IM drive.** V_π = 3 V into 50 Ω, driven **directly from OUT1 and OUT2 with no RF amplifier** (§3b). The
  modulator input is **AC-coupled with a 50 kHz corner**, so every frame must be DC-balanced (§2b).
* **Software.** The board runs Red Pitaya OS 2.07. The design is in **Verilog**, built with a current Vivado
  (§4a).
* **Calibration modes.** The design has a **bypass** mode (y = a), an **acquisition-only** mode, and a
  **triangle-scan test waveform** with alternating signs in successive bins (§3d).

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

## 2b. DC balance for the AC-coupled modulators

The modulator input is AC-coupled with a 50 kHz corner, so τ = 1/(2π·50 kHz) = 3.18 µs. That is about three
frames.

**Why it matters.** In steady state the coupling capacitor removes each waveform's **mean**. A frame of
positive pulses therefore arrives shifted down by its mean.

* The "0" level is then no longer at the null bias, so light leaks into every dark sample: the completion bins on
  OUT2 and the gaps on OUT1.
* The pulse amplitudes shift with the content of the frame.

**How big it is.** Measured in full-scale pulses (FS = largest |amplitude| the channel plays), the per-frame sum is:

| waveform | Σ amplitude / FS |
|---|---|
| OUT1 playing ψ (9 equal positive pulses) | 9.0 |
| OUT1 playing a B or C basis vector | up to 6.2 / 6.9 (mean about 2.2) |
| OUT2 with ψ in, context A | 9.0 |
| OUT2 with ψ in, contexts B and C | 12.0 (with the row signs as stored) |
| triangle scan with alternating signs | 0 (20 bins, an even number) |

**Compensation pulses (as requested).** The empty bins **before** each frame's data carry one compensation pulse
whose area is minus the frame's data area, so every frame has zero mean.

* **Placement.**
  * On OUT1 the compensation for frame n sits in bins 21–25 of frame n−1, immediately before the data.
  * Its area is known from the prep vector and the pulse template, so Python can precompute it.
* **Shape.** The pulse is flat across the whole bin (all 5 samples). That gives the lowest level for the area
  needed.
* **Number of bins.** The number of compensation bins n_c is programmable, default 4. The fifth empty bin is left
  dark as a **guard** before bin 1, because the SNSPD's dead time after a click in a compensation bin would
  otherwise suppress clicks in bin 1.
* **It makes light.** At null bias a negative drive gives as much light as a positive one. Compensation bins
  therefore show up at the homodyne, where they are not integrated, and at the SNSPD, where the time tagger
  gates them out. For ψ the compensation carries about as much optical energy as the data, so it can cost up to
  about half the SNSPD's count budget.
* **Capacity.** The compensation needs |Σ| × w FS·samples, where w is the data pulse width in samples. It has
  n_c × 5 FS·samples available.
  * With n_c = 4 (20 samples), ψ on OUT1 fits for w ≤ 2.2, and OUT2 with 12 FS for w ≤ 1.7.
  * With all 5 empty bins (25 samples), ψ fits for w ≤ 2.7.
  * If the compensation would exceed full scale, the FPGA clips it and counts the event (status register), and
    Python warns at load time for OUT1.
* **OUT2 needs a different window.** Its compensation depends on y, but Σ_j y_j = (column sums of U)·a is just one
  more accumulator, ready together with y. To put it *before* the data, OUT2's 25-bin window must start once Σy is
  known, about 1.0–1.1 µs after OUT1's frame start (§3a). OUT2 data therefore lags OUT1 data by about 1.2–1.3 µs
  rather than exactly 1 µs. It is a fixed, programmable offset, and the time tagger just uses it.

**Free ways to shrink the DC content.** These change no probability and no ray.

* **Row signs on OUT2.** A basis vector and its negative are the same ray. Choosing the signs of B's and C's event
  rows half +, half − makes **Σ_j y_j = 0 exactly for ψ** in B and C (6 + 6 events at ±1/√12). Then OUT2 needs no
  compensation for ψ. In A there are 9 events of 1/3, an odd number, so the best is 1 FS if its rows may also
  be flipped. The Python driver can choose
  these signs when it loads the matrices; `H33_alt.npz` and its L∞ are unchanged. **(?)**
* **Signs of ψ.** Flipping the signs of some coordinates turns ψ into (±1,…,±1,0,…,0)/3. This is the same
  physics, because A stays the identity up to row signs. With five + and four − on OUT1, ψ's sum drops from 9 FS
  to 1 FS. It changes the convention you chose, so it is your call. **(?)**

**Residual droop.** Zero mean per frame removes the offset, but within a frame the baseline still wanders by about
(1/τ) × (cumulative area so far).

* For ψ with w = 2.5, that is up to 9 × 2.5 × 8 ns / 3.18 µs ≈ **6% of FS** in the gaps. A 6% field error is a
  0.3% intensity leak, comparable to a 25–30 dB extinction ratio.
* An optional **first-order pre-emphasis** in the FPGA, u = v + (1/τ)∫v, cancels this. It is bounded because
  every frame now has zero mean. It needs about 6% DAC headroom and a calibrated τ per channel (§3d).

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
| DC balance | per channel: a compensation pulse in the n_c bins before the data (area = −Σ data area; for OUT2 from an extra accumulator Σ_j y_j); optional first-order pre-emphasis with programmable τ; clip counter (§2b) |
| test pattern | triangle scan with alternating sign per bin, on OUT1 and/or OUT2 (§3d) |
| diagnostics | a ring buffer of a and y for the last N frames, readable from Python; raw ADC capture of whole frames (125 samples each) for setting `bin_delay` and templates; per-bin statistics; hold status and a hold counter |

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

## 3a. Latency and throughput of the matrix multiply (estimate)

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

## 3b. Driving the modulators without an amplifier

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

## 3c. DIO pins to BNC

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

## 3d. Operating and calibration modes

| mode | OUT1 | IN1 → processing | OUT2 |
|---|---|---|---|
| **run** | prep vector (+ compensation) | bins → a → y = U_k a | y (+ compensation) |
| **bypass** | prep vector | bins → a → y = a | a, i.e. U = identity, all 20 bins |
| **acquisition only** | prep vector | bins → a; captured, no multiply | 0 |
| **triangle scan** | test waveform (or prep vector) | as selected | test waveform (or y) |

**Triangle scan.** Bin i plays (−1)^i · L(n) × the pulse template, where L(n) is a triangle wave in the frame index
n. It runs from −FS to +FS and back over a programmable number of frames.

* The alternating sign makes every frame's sum zero, so it needs **no compensation** and is immune to the AC
  coupling.
* **Uses:**
  * OUT1 → IN1 measures the IM1 transfer curve, the homodyne gain and its sign, which gives the arcsin table and
    the IN1 scaling;
  * OUT2 → SNSPD measures the IM2 intensity curve;
  * with a slow scan, it tests the τ of the pre-emphasis.
* **Open:** should L step once per frame (a slow scan, one level per frame), or also step from bin to bin within
  a frame (a fast staircase)? **(?)**

The **hold** (§2a) overrides every mode.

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
rp.mode("run")                          # "run" | "bypass" | "acquire" | "triangle"
rp.set_triangle(period_frames=1000, amplitude=1.0, outputs=("OUT1",))
rp.set_dc_balance("OUT1", n_comp=4, preemphasis_tau=3.18e-6)   # tau=None switches pre-emphasis off
rp.capture_raw(frames=10)               # raw ADC samples, 125 per frame
rp.start(); a, y = rp.capture(frames=1000); rp.stop()
rp.hold_status()                        # DIO0_P level, software hold, number of hold events
rp.hold(True); rp.hold(False)           # software hold (OR'ed with DIO0_P)
```

## 4a. Software and toolchain

* **Board.** Red Pitaya OS **2.07**. On OS 2.0x a custom bitstream is converted to `.bit.bin` with Xilinx
  `bootgen` (`-arch zynq -process_bitstream bin`) and loaded with `fpgautil -b fpga.bit.bin`. That keeps the stock
  device tree, which is enough here because the design only uses the PS's AXI port for registers and BRAM. From OS
  2.07, `overlay.sh` can also load a bitstream together with a device-tree overlay.
* **Vivado.** Any recent release that supports the Zynq-7010 in the free edition works for a bitstream loaded this
  way. I suggest **Vivado 2024.2**, a mature release. Red Pitaya's own FPGA project scripts target an older
  version; check their FPGA repository's README. We use them only as a reference for the pin constraints (`.xdc`)
  and the PS7 settings, not as a build base. **(?)**
* **HDL.** Verilog, with a self-contained top level: ADC/DAC interfaces, the data path of §3, and an AXI-Lite
  register block plus BRAM for the PS. A testbench drives it from the Python reference model (`h33.py` and
  `H33_alt.npz`).
* **Python.** The driver runs on the board and accesses `/dev/mem`. A PC client is optional.

## 5. Hardware facts

These are from Red Pitaya's documentation; check them against your board.

* Zynq 7010 SoC: dual-core ARM A9 and an FPGA with 80 DSP48E1 slices.
* **IN1, IN2**: 14-bit, 125 MS/s, about DC–50/60 MHz. The jumper selects ±1 V (LV) or ±20 V (HV). Inputs are high
  impedance (1 MΩ), so a 50 Ω homodyne output needs external termination.
* **OUT1, OUT2**: 14-bit, 125 MS/s, about ±1 V. The 50 Ω source gives about ±0.5 V into 50 Ω, which is ±V_π/6
  for these IMs (§3b).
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
* the hold on DIO0_P, with its details;
* the optics: same laser, external LO servo;
* the photon level: bright at the homodyne, single photon at the SNSPD;
* context switching: through the Python API;
* the IM drive: V_π = 3 V, no amplifier, AC-coupled at 50 kHz;
* the software: RP OS 2.07, Verilog, a current Vivado;
* the calibration modes: bypass, acquisition only, triangle scan with alternating signs, DC-balancing
  compensation.

**Still open:**

1. **Triangle scan.** Should L step once per frame (a slow scan), or also from bin to bin within a frame (§3d)?
2. **Row signs on OUT2.** May the driver choose the signs of B's and C's event rows (half +, half −) so that OUT2
   needs no compensation for ψ? A's rows could be flipped too (§2b).
3. **Signs of ψ.** Keep ψ = (1,…,1,0,…,0)/3 with 9 FS of compensation per frame on OUT1? Or allow
   (±1,…,±1,0,…,0)/3, which leaves 1 FS (§2b)?
4. **Compensation layout.** Is a default of 4 compensation bins plus 1 dark guard bin before the data right? And
   what is the data pulse width w? It has to be about 2.2 samples or less for ψ to fit (§2b).
5. **Pre-emphasis.** Include the optional first-order pre-emphasis against the remaining droop of about 6% FS?
   Where does the 50 kHz coupling sit (a bias-tee or the IM's RF port), and is it close to first order?
6. **Vivado.** Is 2024.2 acceptable (4a)?
7. **Time tagger.** Which time tagger records the SNSPD clicks, and is its sync input 50 Ω or high impedance
   (3c)?

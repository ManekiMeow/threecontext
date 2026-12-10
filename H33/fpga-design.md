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
  on DIO0_P** for the rest of the lab, such as the SNSPD time tagger.
* **Hold on DIO1_P.** While DIO1_P is high, OUT1, OUT2 and DIO0_P are zero and nothing is computed (§3).
  (Until 9 Nov the two pins were the other way round; the sync is on DIO0_P and the hold on DIO1_P.)
* **Optics.** IM1 and IM2 are fed by the **same laser**. An **external servo** locks the homodyne LO phase, so the
  Red Pitaya does no phase locking.
* **Photon level.** The light is **bright at the homodyne**, so the amplitudes a_i are classical with high SNR. It
  is attenuated to **single-photon level at the SNSPD**.
* **Context switching.** The context is chosen through the Python API, and a change takes effect from the next
  frame. The FPGA does not switch contexts by itself.
* **Hold details (§2a)** are confirmed as proposed: immediate hold, an unconnected pin means run, a software hold
  OR'ed with DIO1_P, and a fresh frame 0 on release.
* **IM drive.** V_π = 3 V into 50 Ω, driven **directly from OUT1 and OUT2 with no RF amplifier** (§3b). The
  modulator input is **AC-coupled with a 50 kHz corner**, so every frame must be DC-balanced (§2b).
* **Software.** The board runs Red Pitaya OS 2.07. The design is in **Verilog**, built with a current Vivado
  (§4a).
* **Calibration modes.** The design has a **bypass** mode (y = a), an **acquisition-only** mode, and a
  **triangle-scan test waveform** with alternating signs in successive bins. The level steps **once per frame**
  (§3d).
* **Signs for DC balance (§2b).** Both free sign choices are used. ψ has mixed signs on the nine points, and the
  event rows of B and C carry signs that make OUT2's sum zero for ψ. The realization actually loaded is
  **`H33_alt_balanced.npz`**, written by `dc_balance.py`.
* **Pulse shape.** Each 40 ns bin is **4 samples on, 1 sample off: a 32 ns pulse** (§2).
* **Corrections.** **Arcsin predistortion** and **first-order pre-emphasis** are both in the design, on both
  outputs. They matter more if an RF driver is added later.
* **Window offsets.** The optical delays are cut to length, so OUT2's window can start wherever the processing
  needs it to (§2b).
* **Time tagger.** Since 10 Dec the FPGA tags the SNSPD's clicks itself, on IN2, and a workstation reads the tags
  over Ethernet (§3f). The external Swabian tagger and the 1 MHz sync it needed are no longer required; the sync
  output stays in the image.
* **Vivado 2024.2** (§4a).

**Implementation (8 Nov):** the Verilog, Python driver, testbenches and Vivado 2024.2 build scripts are in
[`fpga/`](fpga/README.md). The design follows this note: the register map, fixed-point formats and bring-up steps
are in `fpga/README.md`. Simulation passes bit-exactly; the Vivado build and the hardware are not tested yet.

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
 125 MHz clock (PLL from 10 MHz) ─▶ ext. clock in     DIO1_P (E1) ◀─ hold     DIO0_P (E1) ─▶ 1 MHz sync
 SNSPD pulses ─▶ IN2 (threshold + time tag per click) ─▶ tag ring ─▶ Ethernet ─▶ workstation     (§3f)
```

* **Preparation (OUT1 → IM1).** OUT1 drives IM1 with one 20-bin pulse train per frame. The train is either
  * the state ψ = (1,…,1,0,…,0)/3, or, as loaded, its DC-balanced form ψ′ = (±1,…,±1,0,…,0)/3 (§2b), or
  * any basis vector b of a context, to check orthogonality. Preparing b and measuring context l should give
    |⟨b′|b⟩|², which is zero exactly on the non-edges of H33.

  Homodyne detection sees the **sign** of each amplitude, so IM1 has to make signed real fields. That means
  biasing it at null and driving it on both sides, where the field is ∝ sin(πV/2V_π).
* **Measurement (IN1).** The homodyne signal is integrated over each time bin to give a real amplitude a_i,
  including its sign. An external servo locks the LO phase to the signal (both come from the same laser).
* **Interferometer (FPGA).** The FPGA computes y = U_k a, where U_k is the real 20×20 matrix of context k
  (`bases[k]` in `H33_alt_balanced.npz`, the DC-balanced form of `H33_alt.npz`). For A it is the identity.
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

* **Pulse shape.** A 40 ns bin is 5 DAC samples. The data pulse is **4 samples on, 1 sample off: 32 ns** with an
  8 ns gap, programmable as a 5-sample template.
  * With 50–60 MHz of analog bandwidth (rise time about 6–7 ns), a one-sample gap does not fully return to zero.
    Expect a few percent of **crosstalk into the next bin**, at the homodyne and at the SNSPD.
  * The crosstalk is linear in the drive, so it can be measured: play single-bin vectors in bypass mode and fit a
    20×20 crosstalk matrix C.
  * The input side can then be folded into the loaded matrix, using U·C⁻¹ in place of U. This changes the
    coefficients and their L∞ slightly.
  * If the output side turns out too large, the template can go back to 3 + 2 samples by register, with no
    rebuild.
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
  * The FPGA counts 125 samples per frame. It outputs the **1 MHz sync on DIO0_P** (3.3 V): high for a
    programmable number of samples at a programmable offset in the frame, by default 8 samples (64 ns) starting at
    bin 1 of OUT1. The sync is derived from the same clock, so it has no jitter relative to the pulses.
  * The timing is written in samples: 5 per bin and 125 per frame. At 125 MHz that is 40 ns per bin and 1 µs per
    frame.

## 2a. Hold (DIO1_P)

DIO1_P (connector E1, 3.3 V) is a **hold input**.

**While DIO1_P is high:**

* OUT1 and OUT2 output **0**, the DAC's zero code. With IM1 and IM2 biased at null, that means no light.
* **DIO0_P is held low**, so no syncs are sent.
* **Nothing is computed.** The frame counter stops, the ADC samples are ignored, and the bin integrator and the
  multiply-accumulators are cleared. Diagnostic capture skips the held time, and any frame cut short by the hold is
  thrown away.
* The configuration is kept: the prep vector, the context, the timing and the look-up tables. Python can still
  change them during the hold.

**On release (DIO1_P goes low):**

* A **new frame 0** starts on the next clock edge after the synchronizer. OUT1 plays the prep vector, and DIO0_P
  sends its sync again.
* OUT2 stays at 0 for the first frame after release, because nothing has been computed yet. Its first output is
  the result of the first full input frame, so **OUT2 never plays a frame that was interrupted**.

**Timing and reading it back.**

* DIO1_P passes through a 2-flip-flop synchronizer. The outputs go to zero about 3 clock cycles plus the DAC
  pipeline after the rising edge, roughly 30–50 ns, to be measured.
* Hold acts **immediately**, even mid-frame.
* Python can read the hold state, count the hold events, and **force a hold by register**. The software hold is
  OR'ed with DIO1_P.
* DIO1_P has a pull-down, so an unconnected pin means **run**.

## 2b. DC balance for the AC-coupled modulators

The modulator input is AC-coupled with a 50 kHz corner, so τ = 1/(2π·50 kHz) = 3.18 µs. That is about three
frames.

**Why it matters.** In steady state the coupling capacitor removes each waveform's **mean**. A frame of
positive pulses therefore arrives shifted down by its mean.

* The "0" level is then no longer at the null bias, so light leaks into every dark sample: the completion bins on
  OUT2 and the gaps on OUT1.
* The pulse amplitudes shift with the content of the frame.

**How big it is.** Measured in full-scale pulses (FS = largest |amplitude| the channel plays), the per-frame sum is
shown below. "Balanced" is `H33_alt_balanced.npz`, after the free sign choices further down; the numbers are from
`dc_balance.log`.

| waveform | Σ / FS, as stored (`H33_alt.npz`) | Σ / FS, balanced |
|---|---|---|
| OUT1 playing ψ | 9 | **1** |
| OUT1 playing a basis vector (orthogonality tests), worst of 60 | 6.89 | **4.42** |
| OUT2 with ψ in, context A | 9 | **1** |
| OUT2 with ψ in, contexts B and C | 12 | **0** |
| OUT2, any of the 60 test preps, contexts B and C, worst | 7.24 / 7.99 | **3.87 / 3.92** |
| triangle scan with alternating signs | 0 | 0 |

**Compensation pulses (as requested).** The empty bins **before** each frame's data carry one compensation pulse
whose area is minus the frame's data area, so every frame has zero mean.

* **Placement.**
  * On OUT1 the compensation for frame n sits in bins 21–25 of frame n−1, immediately before the data.
  * Its area is known from the prep vector and the pulse template, so Python can precompute it.
* **Shape.** The compensation pulse is flat across all 5 samples of each compensation bin, consecutive from
  bin to bin. That gives the lowest level for the area needed.
* **Number of bins.** The number of compensation bins n_c is programmable, default 4. The fifth empty bin is left
  dark as a **guard** before bin 1, because the SNSPD's dead time after a click in a compensation bin would
  otherwise suppress clicks in bin 1.
* **It makes light.** At null bias a negative drive gives as much light as a positive one. Compensation bins
  therefore show up at the homodyne, where they are not integrated, and at the SNSPD, where the time tagger
  gates them out. With the balanced signs this light is small. For ψ′ the compensation carries 1 FS·w spread
  over 20 samples (0.2 FS), which is about 1% of the data's optical energy.
* **Capacity.** The compensation needs |Σ| × w FS·samples, where w is the data pulse width in samples (now 4).
  It has n_c × 5 FS·samples available: 20 with n_c = 4.

  | case | needs | compensation level |
  |---|---|---|
  | ψ′ (OUT1, and OUT2 in A) | 1 × 4 = 4 | 0.2 FS |
  | ψ′ on OUT2 in B or C | 0 | none |
  | worst orthogonality test, OUT1 | 4.42 × 4 = 17.7 | 0.88 FS |
  | worst orthogonality test, OUT2 | 3.92 × 4 = 15.7 | 0.78 FS |

  **Everything fits with 4 bins**, which leaves bin 25 as the SNSPD guard. Without the sign choices, ψ alone would
  need 36 FS·samples and would not fit. If the compensation would exceed full scale, the FPGA clips it and counts
  the event (status register), and Python warns at load time.
* **The arcsin table comes first.** The coupling capacitor acts on the drive *voltage*, so the compensation area
  is computed after the arcsin table: −Σ_j LUT(v_j) × w. On OUT1 Python precomputes it. On OUT2 the FPGA puts the 20
  y_j through the table one by one (20 cycles) and sums them. That fits easily, because the OUT2 window offset is
  free. For ψ′ in B and C the |y_j| are all equal, so the sum is still exactly zero.
* **OUT2 needs a different window.** Its compensation depends on y, so it can only be played once y is known
  and has gone through the table: about 1.0–1.3 µs after the start of OUT1's frame (§3a). OUT2's 25-bin window
  (compensation first, then data) therefore starts there. OUT2 data lags OUT1 data by about 1.2–1.5 µs, a fixed,
  programmable offset. The optical delays are cut to length, so this costs nothing, and the time tagger just
  uses the offset.

**Free sign choices (adopted; `dc_balance.py` → `H33_alt_balanced.npz`).** These change no probability and no
ray, and L∞ stays 0.351236. All searches are exhaustive.

* **Coordinate signs.** D = diag(±1) flips coordinates, mapping ψ → Dψ and b → Db for every basis vector.
  * A stays exactly the identity, because D e_i = ±e_i is the same ray.
  * On the nine points, ψ′ gets five + and four −, so its sum drops from 9 FS to 1 FS. Context A on OUT2 then
    sees y = ψ′ and gets 1 FS too.
  * Among all such D, including the signs of coordinates 10–20, D minimizes the worst sum of the 60 basis vectors
    that OUT1 prepares for orthogonality tests: from 6.89 FS to 4.42 FS.
  * Result: ψ′ = (1,−1,1,−1,−1,−1,1,1,1,0,…,0)/3.
* **Row signs of B and C.** A basis vector and its negative are the same ray.
  * The signs are chosen so that ψ′'s outputs in B and C are six +1/√12 and six −1/√12, giving **Σ_j y_j = 0
    exactly**.
  * Among those, they minimize OUT2's worst sum over all 60 test preparations: from 7.2–8.0 FS to 3.9 FS.
  * A's rows are not flipped.

**Residual droop.** Zero mean per frame removes the offset, but within a frame the baseline still wanders by about
(1/τ) × (cumulative area so far).

* **For ψ′ with w = 4:** the running sum, starting from the −1 FS compensation, peaks at 3 pulse areas. That is
  3 × 4 × 8 ns / 3.18 µs ≈ **3% of FS**: a 3% field error, or a 0.1% intensity leak, comparable to a 30 dB
  extinction ratio.
* **For the orthogonality tests:** up to a few % more.
* **First-order pre-emphasis** in the FPGA cancels this: u = v + (1/τ)∫v, in the voltage domain after the arcsin
  table. It is bounded because every frame has zero mean.
  * It is **included**, with τ calibrated per channel and switchable off. It needs about 3–5% of DAC headroom.
  * If the coupling is not first order, which is likely with an RF driver added, the pre-emphasis can be widened
    to a short programmable IIR or FIR stage.

## 3. FPGA data path

| block | implementation |
|---|---|
| bin integrator | 5-tap weighted sum per bin, with a programmable delay |
| matrix multiply | streaming: as each a_i arrives, 20 multiply-accumulators add U[j,i]·a_i into y_j. That is 20 DSP48 slices, out of 80 on the Zynq 7010. |
| matrix storage | the 3 contexts (or any user matrix) as fixed-point coefficients in block RAM; switch context by register, effective from the next frame |
| prep generator | stores ψ and all 60 basis vectors (or any user vector) and plays the selected one on OUT1 with the pulse template |
| output chain (OUT1 and OUT2) | amplitude → arcsin look-up table → pulse template (4 + 1 samples) → compensation bins → first-order pre-emphasis → DAC |
| frame / sync generator | 125-sample frame counter; DIO0_P sync pulse with programmable offset and width |
| hold logic | DIO1_P synchronizer, OR'ed with a software hold register; when active it zeroes OUT1, OUT2 and DIO0_P, stops the frame counter and clears the integrator and accumulators (§2a) |
| DC balance | per channel: a compensation pulse in the n_c bins before the data, with area −Σ_j LUT(v_j) × w (on OUT2 summed by the FPGA after the table); pre-emphasis with programmable τ; clip counter (§2b) |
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

The DIO pins sit on connector **E1**, a 2×13 header with 2.54 mm pitch. Take DIO1_P, DIO0_P and GND to a small
breakout box with panel-mount BNCs: signal to the centre, GND to the shield. Check the pin numbers against the E1
pinout in Red Pitaya's documentation before wiring.

* **DIO0_P (sync out).** This is 3.3 V LVCMOS with only a few mA of drive, so it **cannot drive a 50 Ω-terminated
  input** to a proper logic level. Either:
  * set the receiving input (time tagger or counter) to high impedance and fit about **33 Ω in series** at the
    source, which makes a series-terminated line, or
  * fit a **line driver** on the breakout, for example a 74LVC1G125 or similar, powered from E1's 3.3 V, if the
    input must stay at 50 Ω. Even then, expect well under 3.3 V into 50 Ω and set the receiver's threshold to
    match, for example 0.5–1 V.
* **DIO1_P (hold in).** The maximum is **3.3 V + 0.55 V; the pin is not 5 V-tolerant.**
  * A 3.3 V source can connect directly.
  * A 5 V TTL source or a pulse generator set higher needs a 5 V-tolerant buffer on 3.3 V (for example a 74LVC1G17)
    or a level shifter.
  * A series resistor (about 1 kΩ) with clamp diodes to 3.3 V and GND is the minimum protection.
  * Terminate in 50 Ω only if the source expects a 50 Ω load. The internal pull-down keeps an open BNC at "run".
* **Time tagger.** A Swabian time tagger with 8 channels. Swabian's inputs are, as far as I know, 50 Ω with an
  adjustable trigger level; check this for your model. So the DIO0_P sync needs the **line driver** option above,
  with the tagger's trigger level set to about 0.5 V.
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
* **L steps once per frame**, so every bin of a frame has the same |level|, and L sweeps over the programmable
  number of frames.

The **hold** (§2a) overrides every mode.

## 3e. Option: channel 1 on a 25 MHz subcarrier (simulated 8 Dec, not decided)

**Idea.**
* **Drive.** IM1 is biased a little off null, by u = θ in field units (E ∝ sin u), so some carrier comes through.
  Bin j carries one 25 MHz cycle of amplitude a_j: OUT1 plays a_j·sin(2πk/5), k = 0…4, so a 40 ns bin is exactly
  one cycle.
* **Lock.** The LO is locked to the carrier at the top of the fringe.
* **Detection.** IN1 resolves the 25 MHz sideband in each bin with a zero-mean 5-tap matched filter.
* **Linearity.** The sideband is 2 cos θ · J₁(m) ≈ cos θ · m (1 − m²/8), where m is the drive phase. It is
  linear and signed for weak drive, whatever the carrier is.
* **LO phase.** An LO phase error φ only scales every bin by cos φ ≈ 1 − φ²/2, which the normalization over
  the bins removes.

**What it buys.**
* **The carrier no longer matters.** IM1's bias point and its drift, the leakage set by the extinction ratio,
  and an LO phase error all reach the carrier or the slow baseline. The zero-mean taps reject both.
  * The present pulse scheme is different: its matched filter has DC gain, so any slow offset in the measured
    quadrature adds the same value to every bin. Such offsets are a bias drift, or the null leakage projected by
    an LO phase error.
* **Every bin has zero area.** OUT1 then needs no compensation pulses and no pre-emphasis, and an AC-coupled
  homodyne detector is fine.
* **The LO has a carrier to lock to.** The null-biased IM gives none.

**Simulation** (`sideband_sim.py`, results in `sideband_sim.log`).
* **Model.** Steady-state frames at 1 GS/s with:
  * 2nd-order 60 MHz drive and detector bandwidths;
  * IM1 AC-coupled at 50 kHz;
  * an MZM with arm imbalance (ER) and chirp;
  * a 14-bit DAC with the arcsin table.
* **Calibration** is done as on the bench: an offset frame, the input taps, and a 20×20 crosstalk matrix.
* **Test.** After calibration, the bias or the LO phase is moved. Then ψ′ and the 60 basis vectors are measured
  at full scale.
* **"Leak"** is the largest probability on an event that should be dark (compare 1/ER = 10⁻³ at 30 dB). SNR is
  the white-noise penalty per bin against the pulse scheme.

| after calibration | pulse (now) | pulse, zero-mean taps | subcarrier (θ = 0.3) |
|---|---|---|---|
| nothing changed | 8·10⁻⁸ | 2·10⁻⁶ | 3·10⁻⁷ |
| IM1 bias moves 0.01 rad (0.6% of V_π) | 4.5·10⁻³ | 2·10⁻⁶ | 3·10⁻⁷ |
| LO phase off by 0.1 rad (ER 30 dB) | 5·10⁻⁴ | 2·10⁻⁶ | 3·10⁻⁷ |
| LO phase off by 0.05 rad, ER 20 dB | 1.3·10⁻³ | | 3·10⁻⁷ |
| SNR per bin | 0 dB | −10 dB | −3.3 dB (−1.9 dB at 100 MHz) |

**Results.**
* **The subcarrier scheme stays below 10⁻⁶** for ER from 15 to 40 dB, bias drifts up to 0.03 rad, LO errors
  up to 0.2 rad, and chirp up to 0.5.
* **Bandwidth** sets the floor: 2·10⁻⁶ at 40 MHz, 6·10⁻⁹ at 100 MHz.
* **Linearity.** Without a table, full scale is 0.86% compressed. The present arcsin table leaves 0.18%, because
  the drive filter rounds the sine. A table fitted to the measured first harmonic would do better.

**Choice of bias.**
* **Lower limit.** Near null the carrier is mostly the imbalance leakage, which is in quadrature with the
  sideband. The carrier-to-sideband phase is about δ(cot θ + tan θ), with δ = 10^(−ER/20).
  * At θ = 0.1 and ER 20 dB that phase is 0.8 rad. The LO, locked to the carrier, then loses 3 dB of the signal.
  * **θ ≈ 0.2–0.3 rad** suits ER ≥ 20 dB. The carrier is then 4–9% of the peak intensity, and the homodyne DC is
    0.8–1.2× the full-scale signal, which needs headroom on a DC-coupled detector.
* **Upper limit.** Larger θ costs SNR (cos θ) and raises the even-order leakage, to 3·10⁻⁶ at quadrature.

**Costs and open points.**
* **SNR.** About 3 dB less, because a sine cycle has 5/8 of the 4-sample pulse's energy at the same peak.
* **LO lock.** The top of the fringe has no slope, so the lock needs a dither, or a lock to the maximum of the
  demodulated sideband.
* **Channel 2 is unchanged.** It uses direct detection at the SNSPD, so IM2's extinction ratio still sets its
  dark-bin floor.
* **No FPGA change is needed.** `TPL_OUT` and `TPL_IN` are signed registers, and the arcsin table works sample
  by sample. A loopback trial is possible on the present image.

## 3f. Clicks on IN2: the FPGA as the time tagger (decided 10 Dec, build 9)

**Idea.** IN2 was idle. The SNSPD's electrical pulses go there; the FPGA detects each pulse with a threshold and
tags it with the time it already knows best, its own frame counter. A workstation reads the tags over the Red
Pitaya's Ethernet port and does all the processing. No external time tagger, no sync signal and no clock to
share: the tags are on the same 125 MHz grid as OUT1, OUT2 and IN1.

**Is the ADC good enough?** It samples every 8 ns with about 50 MHz of analog bandwidth.

* A pulse with a ~1 ns edge and a decay of 10 ns or more is smeared to an edge of about one sample, and at least
  one sample lands well up the pulse. The input noise is about 5 codes RMS (0.6 mV on LV), so a pulse of 100 mV or
  more is far above it. Very short pulses (a few ns) lose height in proportion: check the pulse heights the tags
  report (below), and add a low-pass of 20–30 MHz in front if the smallest are too close to the threshold. A
  discriminated (digital) output of the SNSPD driver, 8 ns or longer, works as well. An envelope detector is not
  the right part: it is for RF bursts, and the pulse is already at baseband. What a too-short pulse needs is
  stretching, and a low-pass does that.
* LV range (±1 V), with a 50 Ω terminator at IN2 (the input itself is 1 MΩ).
* The bins are 40 ns, so the 8 ns grid resolves 5 positions per bin. Each tag also carries the two samples around
  the threshold crossing, so the workstation can interpolate the crossing within the sample (0.03 ns RMS on the
  loopback's identical pulses; with a real detector the spread of pulse heights and its jitter set the figure) and
  can see the pulse height, for example to move the threshold or to gate out a bin's edges.

**Detection** (`rtl/h33_tag.v`). A click is the first sample at or above the threshold after a sample below the
re-arm level (hysteresis, so noise on a slow tail does not click twice). An optional hold-off of 0–255 samples
after a click blocks the detector's afterpulses or ringing. Polarity is selectable.

**Tag.** Two 32-bit words: the frame number (25 bits) and the frame sample (0–124) of the first sample above the
threshold, and the two samples around the crossing. The frame sample is the index a raw capture of IN2 gives the
same sample, so the delay calibration works as for IN1: play one strong pulse in bin 0 and see where its clicks
land (`rp.measure_tag_delay()`).

**Readout.** The tags go into a ring of 8192 in block RAM. `h33_tags.py serve` on the board copies new tags to
its standard output (read by the workstation through ssh, so only ssh has to pass the network) or to a TCP
socket; `h33_tags.py receive` on the workstation decodes and histograms them. If the reader falls behind by
more than the ring, the stream carries a marker with the number of tags lost, so a loss is never silent.

**Rates.** The SNSPD's dead time is of the order of a bin, so the experiment wants well under one click per frame
(1 µs): 10⁵ clicks per second are 0.8 MB/s on the wire. The readout on the board is the limit, not the Ethernet:
at 10⁶ clicks per second (one in every frame) the board still read every tag and 10⁷ consecutive tags reached
the workstation through ssh with none lost (`fpga/README.md`).

**What is not there:** an FPGA-side histogram (the workstation makes it from the tags), and gating by bin in the
FPGA (also left to the workstation, which has the sub-sample times).

## 4. Python interface

Python on the Red Pitaya's ARM processor writes FPGA registers and block RAM through `/dev/mem`. Optionally, a
thin client on the lab PC talks to it over the network. **(?)**

```python
rp = H33Pitaya()                        # loads the bitstream, maps the registers
rp.load_realization("H33/H33_alt_balanced.npz")  # writes U_A, U_B, U_C and all prep vectors to BRAM
rp.prepare("psi")                       # or rp.prepare(("B", 3)) = basis vector 3 of context B, or rp.prepare(vec)
rp.interferometer("C")                  # or "A", "B", or any 20x20 matrix; takes effect from the next frame
rp.set_timing(bin_delay=..., out_offset=..., template_in=[...], template_out=[...])
rp.set_output_lut(...)                  # IM2 calibration (and IM1 arcsin predistortion)
rp.set_sync(offset=0, width=8)          # DIO0_P sync pulse, in samples
rp.mode("run")                          # "run" | "bypass" | "acquire" | "triangle"
rp.set_triangle(period_frames=1000, amplitude=1.0, outputs=("OUT1",))
rp.set_dc_balance("OUT1", n_comp=4, preemphasis_tau=3.18e-6)   # per output; tau=None switches pre-emphasis off
rp.capture_raw(frames=10)               # raw ADC samples, 125 per frame
rp.start(); a, y = rp.capture(frames=1000); rp.stop()
rp.hold_status()                        # DIO1_P level, software hold, number of hold events
rp.hold(True); rp.hold(False)           # software hold (OR'ed with DIO1_P)
```

## 4a. Software and toolchain

* **Board.** Red Pitaya OS **2.07**. On OS 2.0x a custom bitstream is converted to `.bit.bin` with Xilinx
  `bootgen` (`-arch zynq -process_bitstream bin`) and loaded with `fpgautil -b fpga.bit.bin`. That keeps the stock
  device tree, which is enough here because the design only uses the PS's AXI port for registers and BRAM. From OS
  2.07, `overlay.sh` can also load a bitstream together with a device-tree overlay.
* **Vivado.** Any recent release that supports the Zynq-7010 in the free edition works for a bitstream loaded this
  way. I suggest **Vivado 2024.2**, a mature release. Red Pitaya's own FPGA project scripts target an older
  version; check their FPGA repository's README. We use them only as a reference for the pin constraints (`.xdc`)
  and the PS7 settings, not as a build base. **Agreed: 2024.2.**
* **HDL.** Verilog, with a self-contained top level: ADC/DAC interfaces, the data path of §3, and an AXI-Lite
  register block plus BRAM for the PS. A testbench drives it from the Python reference model (`h33.py` and
  `H33_alt_balanced.npz`).
* **Python.** The driver runs on the board and accesses `/dev/mem`. A PC client is optional.

## 5. Hardware facts

These are from Red Pitaya's documentation; check them against your board.

* Zynq 7010 SoC: dual-core ARM A9 and an FPGA with 80 DSP48E1 slices.
* **IN1, IN2**: 14-bit, 125 MS/s, about DC–50/60 MHz. The jumper selects ±1 V (LV) or ±20 V (HV). Inputs are high
  impedance (1 MΩ), so a 50 Ω homodyne output needs external termination.
* **OUT1, OUT2**: 14-bit, 125 MS/s, about ±1 V. The 50 Ω source gives about ±0.5 V into 50 Ω, which is ±V_π/6
  for these IMs (§3b).
* **E1**: 3.3 V digital I/O. In Red Pitaya's own design DIO0_P is the external trigger input. This design uses
  **DIO0_P as the 1 MHz sync output** and **DIO1_P as the hold input** (assignment swapped on 9 Nov).
* **Sample clock**: an on-board 125 MHz oscillator. A standard Gen 1 board cannot take an external ADC/DAC
  clock; that needs the (discontinued) external-clock variant, an LVDS input enabled by moving two resistors.
  **Your board is modified this way** and is fed from a PLL locked to 10 MHz. Red Pitaya's documentation gives the
  external clock as LVDS between 1 and 125 MHz, and with external clock selected the board needs the clock present
  to boot.

## 6. Questions

**Answered on 8 Nov:**

* the clock: an external PLL locked to 10 MHz gives a 125 MHz sample clock;
* the OUT2 encoding: signed y_j in all 20 bins;
* the timing master: the Red Pitaya, with a 1 MHz sync on DIO0_P;
* the hold on DIO1_P, with its details;
* the optics: same laser, external LO servo, delays cut to length;
* the photon level: bright at the homodyne, single photon at the SNSPD;
* context switching: through the Python API;
* the IM drive: V_π = 3 V, no amplifier, AC-coupled at 50 kHz;
* the software: RP OS 2.07, Verilog, Vivado 2024.2;
* the calibration modes: bypass, acquisition only, triangle scan (alternating signs, one level per frame);
* DC balance: compensation pulses before the data, with both free sign choices;
* the pulse: 4 + 1 samples (32 ns);
* arcsin and pre-emphasis included;
* time tagger: the FPGA itself, on IN2 (§3f; until 10 Dec: a Swabian with 8 channels).

**Still open (none of these block the start of the HDL):**

1. **Coupling.** Where does the 50 kHz coupling sit (a bias-tee or the IM's RF port), and is it close to first
   order? This decides whether first-order pre-emphasis is enough (§2b).
2. **SNSPD pulse.** What do the detector's pulses look like at IN2 (height, polarity, decay time), and does the
   driver have a discriminated output? This decides whether a low-pass is needed in front of IN2 (§3f). (The
   earlier question about the Swabian tagger's inputs is moot: the FPGA tags the clicks.)
3. **Crosstalk.** Is a few percent of bin-to-bin crosstalk with 4 + 1 samples acceptable, given the calibration
   and the fallback to 3 + 2 samples (§2)?

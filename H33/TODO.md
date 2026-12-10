# H33 experiment: to do

Open items after the hardware tests of 7–10 Dec 2026 (`fpga/README.md`, "Hardware test": 52 of 52 checks pass on
build 9, with 50 Ω terminations and LV inputs).

## FPGA, next build

* **Timing margin.** Aim for a setup slack of at least **0.4 ns** (5% of the 8 ns clock); build 9 has +0.351 ns
  (builds 5 and 6: +0.212 and +0.311 ns). Three fixes went into build 9: the prep vector is registered behind its
  slot multiplexer, the bus address/data latch has no clock enable, and two MAC enables are replicated. The worst
  paths now, all between 0.35 and 0.42 ns: bus data from the bridge into the core's latch, OUT2's bin multiplexer
  into its template multiplier, `a` into the MAC multipliers, and `pre_leak` into OUT2's pre-emphasis.
  Next candidates: a pipeline stage after the output channels' bin multiplexer, and replicating `a` (max_fanout).
* **LUT use (45%).** 60% of it, about 4 800 LUTs, is the matrix multiply's 20 variable 48-bit shifts
  `acc >>> y_shift` with their saturation. One shared shifter and saturator after the accumulators would free most
  of it; that also helps the timing. The arcsin table is only 74 LUTs: it sits in block RAM.

## Bench and optics

* **Output level into 50 Ω.** With the terminations, a full-scale DAC code arrives at 0.975 of the LV ADC range,
  about as much as unterminated: the outputs did not halve as a 50 Ω source would. If OUT1/OUT2 really give about
  ±1 V into 50 Ω (not ±0.5 V as `fpga-design.md` §3b assumes), the IMs are driven to ±V_π/3, and `set_lut`'s
  `v_fs` and the light budget change. Check with a scope on a 50 Ω load, and where the terminators sit.
* **IN1 range in the experiment.** Full scale clips the LV ADC in the loopback (a 4-sample pulse overshoots by
  ~30%). Set the homodyne gain so its largest pulse stays below about ¾ of the ADC range.
* **IN1 offset in the experiment.** It drifts (−186 → −168 codes over 8 Dec) and IN1 sits 4–7 codes higher while
  OUT2 plays (the DAC's data lines, whatever the amplitude). Re-measure it at each calibration with OUT2 running,
  and with the homodyne connected (LO on, signal dark), so that the detector's offset is included.
* **Crosstalk calibration with the optics.** Done on the loopback (`fpga/sw/h33_nchv.py --xtalk`, see Done); repeat
  it with the modulators, homodyne and detector in place, where X and Y will differ.
* **IM2 drive response (non-bypass test).** Measure OUT2 → IM2 with light: the transfer curve with the triangle
  scan, the arcsin table, the AC-coupling τ and the pre-emphasis, and the dark-bin leakage at the SNSPD.
* **SNSPD on IN2.** The click tagger is tested with OUT2 pulses only. With the detector: capture its pulse on IN2
  (shape, height, polarity), decide whether it needs a 20–30 MHz low-pass or the driver's digital output (the pulse
  must stay above threshold for ≥ 8 ns), set threshold, re-arm level and hold-off, and run `measure_tag_delay`.
* **DIO.** Test DIO1_P (hold in); skipped so far. The 1 MHz sync on DIO0_P is no longer needed (the FPGA tags the
  clicks itself) and is untested.

## Under consideration

* **Channel 1 with a 25 MHz subcarrier** ("sideband detection", `fpga-design.md` §3e, `sideband_sim.py`).
  Simulated on 8 Dec: it works, and it removes channel 1's sensitivity to IM1's bias, extinction ratio and the LO
  phase, at about 3 dB of SNR. It needs no FPGA change, and its zero-mean input taps would also reject the ADC
  offset. Next steps if wanted: a loopback trial with the sine templates on the present image, then an optical test
  with IM1 biased about 0.3 rad off null and the LO locked at the top of the fringe.

## Done

* 10 Dec, build 9: **click tagger on IN2** (`fpga/rtl/h33_tag.v`, `fpga/sw/h33_tags.py`, ID 0x48330003;
  `fpga-design.md` §3f, `fpga/README.md` "Click tagger"). Threshold with re-arm level, polarity and hold-off; tags
  of frame number, frame sample and the two samples at the crossing in a ring of 8192; streamed to a workstation
  through ssh or TCP. Simulated tag for tag; hardware test 52 of 52 three times; 10⁷ tags at 10⁶ clicks per second
  streamed without loss. The external time tagger and the sync signal are no longer needed.
* 8 Dec: **NCHV test on the loopback with ideal modulators and detector** (`fpga/sw/h33_nchv.py`, `fpga/nchv.log`,
  `fpga/README.md` "NCHV test"): S − D = 2.978 as built and 2.9997 with the crosstalk calibration (U loaded as
  Y⁻¹ U X⁻¹), against the NCHV bound 2 and quantum 3, with D over all 432 orthogonal pairs. Three runs agree within
  1·10⁻⁴; a calibration reused from an earlier run gives the same.
* 8 Dec, build 6: **IN1 offset register** (IN_OFF, 0x090; ID 0x48330002). Subtracted from IN1 before adc_neg, the
  raw capture and the bins; `rp.measure_in_offset()` sets it with OUT1 dark. Simulated bit-exact, hardware test
  43 of 43 three times; ψ's max |p − p_th| 6.0·10⁻³ (was 9·10⁻³). The subcarrier scheme below would not need it
  (its zero-mean taps reject a DC offset), but it does no harm there.
* 8 Dec: 50 Ω terminations and LV inputs: hardware test 41 of 41, three runs in a row. The pre-emphasis now matches
  its prediction (1.00×, was 0.96× on HV); the arcsin table check passes at ½ scale with 1.6% (was 5.0% on the
  unterminated cable; the table itself, 8192 × 13 bit, is fine).

## Housekeeping

* The FPGA work up to build 9 with the click tagger (10 Dec) is committed and pushed on branch H33.

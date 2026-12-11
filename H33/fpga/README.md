# H33 FPGA image for the Red Pitaya STEMlab 125-14 Gen 1

This folder holds the Verilog, Python driver, testbenches and Vivado build scripts for the homodyne + FPGA test of
H33. `../fpga-design.md` describes the experiment and the design decisions.

| folder | contents |
|---|---|
| `rtl/` | `h33_top.v` (board pins, PLL, ADC/DAC interfaces, DIO), `h33_axi_bridge.v`, `h33_core.v` (frame timing, hold, sync, registers, capture), `h33_in.v` (bin integrator), `h33_mac.v` (20×20 multiply), `h33_outch.v` (output channel), `h33_tag.v` (click tagger on IN2), `h33_sdpram.v` |
| `sw/` | `h33_pitaya.py`, the driver; `h33_hwtest.py`, the hardware test; `h33_nchv.py`, the NCHV inequality on the loopback (all OUT1 → IN1, OUT2 → IN2; they run on the Red Pitaya); `h33_tags.py`, the click tags: stream server for the board, receiver, decoder and arrival-time fit for a workstation; `h33_template_x1.csv`, the fit's default pulse template |
| `sim/` | testbenches, `test_tag_fit.py` (the tag decoder and fit on synthetic pulses) and `run_all.sh` (lint plus all simulations and tests) |
| `build/` | `h33.xdc`, `system_bd.tcl`, `build.tcl`, `build.sh` (Vivado and bootgen), `deploy.sh` |

## Status

| | |
|---|---|
| RTL | complete; Verilator lint is clean |
| simulation | **all checks pass** (`sim/run_all.sh`, see below) |
| Vivado build | **builds with Vivado 2024.2, timing met**: build 10 (4-word tags, 11 Dec): worst setup slack +0.335 ns, hold +0.030 ns; 46 % LUTs, 50 of 80 DSPs, 52 of 60 BRAM tiles (the tag ring 32 instead of 16). Build 9 (2-word tags): +0.351 / +0.010 ns, 37 BRAM tiles |
| hardware | **`sw/h33_hwtest.py`: 54 of 54 checks pass** (build 10, three runs in a row) on an unmodified STEMlab 125-14 (on-board clock), OUT1 → IN1 and OUT2 → IN2 cabled with 50 Ω terminations, LV inputs; DIO not tested (see [Hardware test](#hardware-test)) |
| click tagger (IN2) | build 9 (2-word tags): **tags match the model in simulation and the raw capture on hardware; 10⁷ consecutive tags streamed to a workstation at 10⁶ clicks per second, none lost** (see [Click tagger](#click-tagger-on-in2-snspd-readout)); not yet tried with a real SNSPD |
| 4-sample tags (IN2) | build 10 (ID 0x48330004, 11 Dec): tags of 4 words with xa, xb, xc, xd (and xp, xe) for a template fit of the arrival time. **Simulation passes** (tags equal the model in all six samples, also at the closest click spacing and across the whole ring); **the fit reaches 0.05 ns RMS on synthetic pulses** (linear interpolation 0.95–1.35 ns). **Hardware test passes:**
<br>• each tag's six samples equal the raw capture;
<br>• the whole ring reads back in order;
<br>• the board reads 10⁶ tags/s without loss;
<br>• the ssh stream carries 5·10⁵ tags/s without loss (see [Rates](#click-tagger-on-in2-snspd-readout)) |
| NCHV inequality | **S − D = 2.978 as built, 2.9997 with the crosstalk calibration** (NCHV bound 2, quantum 3), on the same loopback with ideal modulators and detector (see [NCHV test](#nchv-test-ideal-modulators-and-detector)) |

## Build and load

```sh
source /tools/Xilinx/Vivado/2024.2/settings64.sh      # vivado and bootgen on PATH
cd H33/fpga && ./build/build.sh                       # -> out/h33.bit.bin, out/timing.rpt, out/utilization.rpt
./build/deploy.sh root@rp-xxxxxx.local                # copies image, driver, H33_alt_balanced.npz; fpgautil -b
```

* On Red Pitaya OS 2.0x a bitstream must be a `.bit.bin` made with `bootgen`. It is loaded with `fpgautil -b` and
  keeps the stock device tree.
* To return to the stock Red Pitaya image, reboot or load it again with Red Pitaya's tools (`overlay.sh`).
* `out/timing.rpt` must show non-negative worst setup and hold slack. `build.tcl` prints both at the end.

## Bring-up on the bench

Run as root on the Red Pitaya, in `/root/h33`:

```python
from h33_pitaya import H33Pitaya
rp = H33Pitaya()                          # checks the FPGA ID; the system starts held (soft hold)
rp.load_realization("H33_alt_balanced.npz")
rp.set_timing()                           # default delays, 4 + 1-sample pulses
rp.set_dc_balance(1, n_comp=4, preemphasis_tau=3.18e-6)   # 50 kHz coupling; tau=None turns pre-emphasis off
rp.set_dc_balance(2, n_comp=4, preemphasis_tau=3.18e-6)
rp.set_lut(1, vpi=3.0, v_fs=0.5); rp.set_lut(2, vpi=3.0, v_fs=0.5)       # arcsin predistortion
rp.interferometer("B"); rp.prepare("psi")
rp.start()                                # release the soft hold; DIO1_P high still holds
```

Then calibrate, in this order:

1. **Clock.** Read `rp.status()["pll_locked"]`; LED 0 is lit when the PLL is locked. The PLL runs from the ADC
   clock: the on-board oscillator on an unmodified board (tested), or the external clock on a board modified for one.
   If that clock is missing the PLL does not lock, register reads return `0xDEADC10C`, and LED 3 lights.
   The four LEDs: 0 PLL locked, 1 hold (DIO1_P or the software hold; `rp.stop()` sets it), 2 heartbeat (toggles
   every 2²⁰ frames, about once a second, and stands still, on or off, while held), 3 an AXI access timed out
   since the bitstream was loaded (sticky).
2. **Signs and the triangle scan.** Run `rp.triangle(out1=True, period_frames=1000)` and look at IN1 with
   `rp.capture_raw()`. If the homodyne sign is inverted, use `rp.set_signs(adc_neg=True)`. Use `dac1_neg` /
   `dac2_neg` if a modulator is biased on the other side of its null. Switch the scan off again with
   `rp.triangle(out1=False)`.
3. **Input offset.** `rp.measure_in_offset()` captures IN1 with OUT1 dark and writes its mean to IN_OFF (about
   −186 codes on the tested board, LV). The input taps do not sum to zero, so without it the offset enters every bin.
   With the homodyne connected, measure it with the LO on and the signal dark, so that it includes the detector's
   offset too.
4. **Input delay.** `rp.measure_in_delay()` plays one pulse in bin 0, finds where it arrives in a raw capture, and
   sets `in_delay`.
5. **Input gain.** Prepare ψ, then `rp.calibrate_input()`. This measures the OUT1 → IN1 gain from the ring buffer
   and scales the input so that |a|₂ ≈ 117 960, which keeps a within 18 bits and y within 16 bits for every
   preparation.
6. **Check.** `a, y = rp.capture(64)`. Then `y**2 / (y**2).sum(1)` should be about 1/12 on B's and C's event bins
   for ψ, and about 0 on the completion bins. `rp.status()` shows clip and late counters, which should be 0 after
   start-up.
7. **Clicks.** With the SNSPD on IN2: look at its pulses (`rp.capture_raw(16, ch=2)`), set the threshold
   (`rp.set_tagger`), and find where bin 0's clicks land (`rp.measure_tag_delay()`), see
   [Click tagger](#click-tagger-on-in2-snspd-readout).

## Frame layout

Times are in samples of 8 ns. Each frame is 125 samples (1 µs); each bin is 5 samples (40 ns).

| | frame samples |
|---|---|
| OUT1 window | starts at `out1_off`: compensation for `5·n_comp` samples, dark up to 24, data bins 0–19 at 25–124 (bin i at 25 + 5i, template 4 on + 1 off) |
| IN1 bins | start at `in_delay`: 20 bins × 5 samples, weighted by `tpl_in` |
| OUT2 window | starts at `out2_off`, same layout as OUT1. It plays the y of an earlier frame; `set_timing` picks an offset just after y is ready (OUT2 data lag OUT1 data by 2 frames) |
| DIO0_P sync | high from `sync_off` (default 25 = OUT1's first data sample) for `sync_width` samples (default 8) |

* After a change, the prep vector and the context take effect within one frame.
* **Hold** (DIO1_P high, or the soft hold): OUT1, OUT2 and the sync are 0 three cycles later. Everything is cleared,
  and on release a new frame 0 starts. The first OUT1 window and the first two OUT2 windows after a release are
  dark.

## Fixed point

| quantity | format |
|---|---|
| amplitudes (prep, y, triangle) | signed 16 bit, ±32767 = DAC full scale |
| templates `tpl_out`, `tpl_in` | signed Q1.15 |
| sample x | sat16((amp × tpl_out[s]) >> 15) |
| DAC code | arcsin table: v = sign(x)·LUT[min(\|x\|>>2, 8191)]; table off: v = x >> 2 (14 bit) |
| compensation | sat14(−(Σ v × round(2²⁰/5n)) >> 20) on 5n samples, so each window sums to 0 within rounding |
| pre-emphasis | u = v + (acc·k) >> 24, acc ← acc + v − (acc >> leak), k = round(2²⁴ T/τ); `set_dc_balance` lowers the template to 95% when it is on |
| input | a_i = sat18((Σ_s tpl_in[s] x_s) >> a_shift) |
| matrix | coefficient = round(U·2^sh) per slot (18 bit, largest power of two that fits), y = sat16((Σ C a) >> y_shift) with y_shift = sh + 2 |

The driver sets every shift and scale (see `sw/h33_pitaya.py`).

## Click tagger on IN2 (SNSPD readout)

IN2 takes the SNSPD's electrical pulses. The FPGA detects each pulse with a threshold and tags it with its own
frame counter, so the tags are on the same 125 MHz grid as OUT1, OUT2 and IN1: no external time tagger, no sync
signal (the DIO0_P sync is still there, but nothing needs it). A workstation reads the tags over Ethernet and does
the processing (`sw/h33_tags.py`). `../fpga-design.md` §3f has the reasoning.

**Signal.** LV range (±1 V), a 50 Ω terminator at IN2. The ADC samples every 8 ns with about 50 MHz of bandwidth,
so a pulse should stay above the threshold for 8 ns or more: an analog pulse with a decay of ≥ 10 ns, or the
driver's discriminated output. For shorter pulses put a 20–30 MHz low-pass in front. Look at the real pulse first
with `rp.capture_raw(16, ch=2)`. The peak-hold board (`../peakdet`, designed but not built or committed yet)
stretches the SNSPD's 0.65 ns pulse to about 107 mV peak (94 mV after the Red Pitaya's front end), 16–18 ns FWHM and
a 33 ns decay, on a 0.24 V baseline; the tag's four samples around the crossing let the workstation time that pulse
to a fraction of a sample ([Arrival time](#arrival-time-of-a-click)).

**Detection** (`rtl/h33_tag.v`), on every 8 ns sample x of IN2 (−x with the negative polarity):

* a **click** is the first sample ≥ threshold after a sample < re-arm level (hysteresis);
* the `holdoff` samples (0–255) after a click cannot click (afterpulses, ringing). A crossing during the hold-off
  clicks when it ends, if the signal is still above the threshold;
* two clicks are at least 2 samples (16 ns) apart. Tagging runs only while the system runs (not in hold).

**Tag** (build 10, ID 0x48330004): four 32-bit words in a ring of 8192 tags (`0x70000`–`0x8FFFF`, 16 bytes per
tag). The samples are signed 14 bit, after the polarity flip. xb is the first sample at or above the threshold, and
the other five are its neighbours, 8 ns apart: xp xa **xb** xc xd xe.

| word | bits | |
|---|---|---|
| 0 | 6:0 | frame sample (0–124) of xb: the index a raw capture of IN2 gives it |
| 0 | 31:7 | frame number, the low 25 bits of FRAME_CNT in that frame (wraps every 33.5 s; `h33_tags.unwrap_frames`) |
| 1 | 13:0 | xa, the sample before xb |
| 1 | 29:16 | xb. The crossing is at sample − (xb − thr)/(xb − xa) (`h33_tags.crossing_time`). xa ≥ threshold marks a click delayed by the hold-off |
| 2 | 13:0 | xc, the sample after xb |
| 2 | 29:16 | xd, the sample after xc |
| 3 | 13:0 | xp, the sample before xa: the baseline in front of the pulse (`fit_time` takes the baseline from its median) |
| 3 | 29:16 | xe, the sample after xd |

Bits 15:14 and 31:30 of words 1–3 are 0. Words 0 and 1 are the tag of build 9 (ID 0x48330003), which had only
those two (8 bytes per tag). The FPGA writes a tag 3 samples after its click, once xe has arrived, as two 64-bit
writes (words 0 and 1, then words 2 and 3) into two 32-bit halves of the ring, so it keeps up with clicks 2 samples
apart. TAG_CNT counts the tags written; a reader keeps its own position and reads the new slots as one block.

**Old captures and old software.** Tags of the 2-word format still parse: `decode(words, words_per_tag=2)` reads
them, and the `Receiver` takes the record size from the stream's header (`words_per_tag`; a header without it, from
an old server, means 2), so it reads old and new servers alike. Arrays saved by the old `receive` (`tags.npz` with
frame, sample, xa, xb) load with `np.load` and work with `crossing_time`, `sample_histogram` and `bin_histogram`;
`fit_time` refuses them with a message (it needs xc and xd). Decoded 2-word tags carry `NO_SAMPLE` (−32768) in xc,
xd, xp and xe. On the board, image and software go together: `H33Pitaya()` checks the ID, so the new driver refuses
build 9 and the old one refuses build 10; `build/deploy.sh` copies `h33_pitaya.py`, `h33_tags.py` and
`h33_hwtest.py` with the image.

### Arrival time of a click

Three estimates, all in frame samples (8 ns):

* `tags["sample"]`: the sample grid;
* `crossing_time(tags, thr)`: the threshold crossing, interpolated linearly between xa and xb. The pulse's edge is
  not straight over 8 ns, and a fixed threshold walks with the pulse height, so for the stretched pulses it is off
  by 1–1.5 ns RMS. It needs only xa and xb, so it works on tags of either format;
* `fit_time(tags, baseline=None, template=None, samples=("xa", "xb", "xc", "xd"))`: a least-squares fit of a pulse
  template g (normalized to a peak of 1) to the samples, x_k = baseline + A·g(8 ns·(s + k − t)), with the amplitude
  A and the time t free for every tag. It scans t on a grid (0.25 ns, then 0.01 ns around the best point, then a
  parabola), over the span from where g reaches 1 % to 8 ns after its peak, which holds every threshold from 1 % to
  100 % of the pulse height, so it finds the global minimum. It returns t, A (codes) and the RMS residual (codes;
  large for a pile-up or a pulse unlike the template, a handle to reject those). About 10⁵ tags per second on a
  workstation.
  * **template**: by default `sw/h33_template_x1.csv`, column `v_rp_V`: the peak-hold board's simulated one-photon
    pulse after the Red Pitaya's 60 MHz front end (copied from `../peakdet/sim/template_x1.csv`). Its t_ns = 0 is
    the detector pulse, so t is the detector pulse's time plus a fixed delay (cable, converters), the same for every
    click. Any other template can be given: a CSV path (`load_template(path, column)`) or (t_ns, v) arrays, e.g. the
    mean pulse of real tags once the board exists;
  * **baseline**: IN2 without a pulse, in codes after the polarity flip, a number or one per tag. None takes the
    median of xp, which is the baseline as long as most pulses come alone;
  * **samples**: any two or more of xp, xa, xb, xc, xd, xe.

Synthetic test (`sim/test_tag_fit.py`): the default template on a 0.24 V baseline, 0.6 mV RMS noise, sampled every
8 ns at a random phase, rounded to codes (8192 per volt), threshold 40 mV above the baseline; the tags come from
`emulate` (the FPGA's decisions) through the 4-word format, 3000 pulses per case. RMS of the time error:

| | linear xa–xb | template fit xa..xd |
|---|---|---|
| one-photon pulses (exactly the template) | 0.95 ns | **0.054 ns** |
| pulse heights spread by 18 % RMS (the template scaled) | 1.35 ns | **0.058 ns** |
| the peak-hold board's Monte Carlo (`../peakdet/sim/rpfit.py`) | 1.6 ns | 0.48 ns |

The synthetic pulses have exactly the template's shape, so only the noise limits the fit (the fit to all six
samples xp..xe gives 0.053 ns, no real gain). The board's Monte Carlo includes what the synthetic test leaves out,
most likely chiefly this: the peak detector's pulse shape changes with the pulse height, while the fit uses one
shape (the board's own noise costs only 0.03–0.09 ns at its output, `../peakdet/sim/mc.log`). That, not the 8 ns
sampling, sets its 0.48 ns. A template measured with the real board (perhaps one per height range) is the way
towards the synthetic figure.

**On the board:**

```python
base, noise = rp.in2_baseline()                   # IN2 without pulses (codes)
rp.set_tagger(level=800, baseline=base)           # threshold base + 800, re-arm base + 400; negative=True, holdoff=N
rp.mode("bypass"); rp.prepare(np.eye(20)[0])      # one strong pulse in output bin 0
s0, hist = rp.measure_tag_delay()                 # frame sample of bin 0's clicks: bin j is s0 + 5 j .. s0 + 5 j + 4
tags, lost = rp.read_tags()                       # frame, sample, xa..xe of the clicks since the last call
```

**On the workstation** (numpy only; copy `h33_tags.py` and `h33_template_x1.csv`):

```
python h33_tags.py receive --ssh root@rp-xxxxxx.local --seconds 5 --start S0 --out tags.npz [--fit]
```

```python
import numpy as np, h33_tags
tags = np.load("tags.npz")["tags"]
t, amp, res = h33_tags.fit_time(tags)             # arrival times (frame samples), heights, residuals (codes)
```

`--ssh` starts the stream on the board through ssh and reads it from the ssh connection, so only ssh has to pass
the network and the board opens no port. With a TCP server instead: `python3 h33_tags.py serve` on the board, then
`python h33_tags.py receive rp-xxxxxx.local` (port 5533; tested only with a client on the board itself, because
the bench PC's security software passes nothing but ssh to the board). The stream is the tagger's settings as one
line of JSON (with `words_per_tag`), then the raw tag words, with a keep-alive marker every 0.5 s while there are no
clicks. If the reader on the board ever falls more than the ring behind, the stream carries a marker with the
number of tags lost, and the receiver reports it. A marker is one tag long: word 0 = 0xFFFFFFFF, word 1 = the
number lost, the rest 0. `--fit` prints a summary of `fit_time` as well. `h33_tags.py` also has `decode`, `encode`,
`sample_histogram`, `bin_histogram` (clicks per output bin, with a gate inside the bin) and `emulate` (the tagger's
decisions on a sample stream, as the FPGA makes them, with all six samples of each tag).

**Rates.** The SNSPD's dead time is about a bin, so the experiment runs well under one click per frame: 10⁵ clicks
per second are 1.6 MB/s with 16-byte tags. Measured with build 9 (8-byte tags) and one click in every frame (10⁶
per second, 8 MB/s): the board reads all of them, and 10⁷ consecutive tags (10 s) arrived at the workstation through
ssh without one lost. Build 10 doubles the bytes, so 10⁶ clicks per second are 16 MB/s. Measured with build 10
(11 Dec):
- The board still reads 10⁶ tags per second without loss.
- The ssh stream to the workstation carries about 6.2·10⁵ tags per second (10 MB/s). At 10⁶ clicks per second the
  ring overflows, and the receiver reports the tags lost.
- At 5·10⁵ clicks per second (hold-off 200, every second frame), 10⁷ consecutive tags (20 s) arrived without one
  lost. That is five times what the experiment needs.

The interpolated crossing time of
the loopback's identical pulses scatters by 0.03 ns RMS; with a real detector its pulse-height spread and jitter set
that figure.

## Register map

Byte offsets from `0x4000_0000`; every access is 32 bits.

| offset | name | bits |
|---|---|---|
| 0x000 | ID (ro) | 0x48330004 (0x48330003: click tags of 2 words; 0x48330002: before the click tagger; 0x48330001: before IN_OFF) |
| 0x004 | CTRL | 0 soft_hold (1 at reset), 2:1 mode (0 run, 1 bypass y = a, 2 acquire), 3 tri1, 4 tri2, 5 comp1, 6 comp2, 7 pre1, 8 pre2, 9 lut1, 10 lut2, 11 adc_neg, 12 dac1_neg, 13 dac2_neg (output code inverted bit by bit, -v - 1: a mirror about the DAC mid-scale), 14 raw_in2 (raw capture source: 0 IN1 after IN_OFF and adc_neg, as integrated, 1 IN2 as received) |
| 0x008 | STATUS (ro) | 0 DIO1_P, 1 hold active, 2 PLL locked, 3 OUT2 engine busy |
| 0x00C, 0x010 | HOLD_CNT, FRAME_CNT (ro) | DIO1_P rising edges; frames |
| 0x014, 0x018, 0x01C, 0x02C | CLIP1, CLIP2, LATE1, LATE2 (ro) | clipped samples; dark windows (no new data) |
| 0x020 | SYNC | 6:0 sync_off, 14:8 sync_width |
| 0x024 | IN_DELAY | 6:0 |
| 0x028 | OUT_OFF | 6:0 out1_off, 14:8 out2_off |
| 0x030–0x040 | TPL_OUT[0..4] | 15:0 Q1.15 |
| 0x044–0x054 | TPL_IN[0..4] | 15:0 Q1.15 |
| 0x058 | NCOMP | 2:0 OUT1 compensation bins (0–5), 10:8 OUT2 |
| 0x05C | SHIFTS | 4:0 a_shift, 13:8 y_shift |
| 0x060 | TRI_LEVEL (ro) | current triangle level |
| 0x064 | SEL | 1:0 context slot, 9:8 prep slot |
| 0x06C, 0x070 | TRI_STEP, TRI_AMP | level step per frame; peak level |
| 0x074, 0x078, 0x07C | PRE_K1, PRE_K2, PRE_LEAK | pre-emphasis gains (signed 18 bit, so k = 2²⁴·8 ns/τ ≤ 131 071: τ ≥ 1.024 µs; the driver refuses less); leak shift |
| 0x080 | CAP | write: 0 arm raw capture, 1 freeze ring, 11:8 raw frames − 1. Read: 0 busy, 1 frozen, 2 raw done. The freeze acts on whole captures: one already started is still written (within 2 frames), later ones are not, so every slot holds a complete a and y |
| 0x084 | RING_CNT (ro) | ring number + 1 of the newest complete capture; it is in slot (RING_CNT − 1) mod 64, the older ones before it |
| 0x088 | CNT_CLR | write 1: clear the clip and late counters |
| 0x08C | CAP_CNT (ro) | input captures started |
| 0x090 | IN_OFF | 13:0 IN1 offset, signed ADC codes (reads sign-extended); IN1 = sat14(±(ADC − IN_OFF)), the sign by adc_neg. Set by `rp.measure_in_offset()` |
| 0x094 | TAG_CTRL | click tagger on IN2: 0 enable, 1 negative-going pulses (−IN2 is compared), 2 write 1: clear TAG_CNT (self-clearing), 15:8 hold-off in samples |
| 0x098 | TAG_THR | 13:0 threshold, 29:16 re-arm level (signed ADC codes, after the polarity flip) |
| 0x09C | TAG_CNT (ro) | tags written since the last clear; the newest is in ring slot (TAG_CNT − 1) mod 8192 |
| 0x10000 | matrix | + slot<<12 + row<<7 + col<<2; signed 18 bit, write only |
| 0x20000 | prep vectors | + slot<<7 + i<<2; signed 16 bit |
| 0x30000, 0x40000 | arcsin LUT OUT1, OUT2 | + i<<2, i < 8192; 13 bit, write only |
| 0x50000, 0x58000 | ring a, ring y (ro) | + slot<<7 + i<<2, 64 slots |
| 0x60000 | raw capture of IN1 or IN2 (ro) | + frame<<9 + sample<<2, 16 frames × 125 (source: CTRL bit 14) |
| 0x70000–0x8FFFF | click tags (ro) | + slot<<4 + word<<2, 8192 slots of 4 words (see [Click tagger](#click-tagger-on-in2-snspd-readout)). Word 0: 6:0 frame sample of xb (the first sample ≥ threshold), 31:7 frame number (FRAME_CNT, low 25 bits). Word 1: 13:0 xa, 29:16 xb. Word 2: 13:0 xc, 29:16 xd. Word 3: 13:0 xp, 29:16 xe. The ring fills two 64 KB regions (7 and 8) |

## Verification

Run `sim/run_all.sh`. It needs `verilator`, `iverilog` (version 12 or 13), and Python with numpy. Without them
(the Windows PC with Vivado), `python sim/run_tb.py [test ...]` runs the core testbench in Vivado's xsim instead
(it picks iverilog when it is on PATH; `H33_SIM=xsim` or `iverilog` chooses), and `python sim/test_tag_fit.py` runs
the host-side tag test; the AXI testbench compiles with `xvlog`/`xelab` as well. There is no lint without
Verilator.

* **Lint.** Verilator `-Wall` on the whole design, with behavioural stubs for the Xilinx primitives and the block
  design. Width warnings are switched off; each one was checked by hand.
* **AXI bridge (`tb_axi.v`).** AXI3 at 100 MHz, the core at 125 MHz. It checks single and burst reads and writes,
  response IDs, and the timeout with the core clock stopped (`0xDEADC10C`), with recovery afterwards.
* **Core in loopback (`run_tb.py` + `tb_core.v`).** The testbench is configured through the real driver, with OUT1
  fed back into IN1. In every scenario OUT1, the ring buffer a, the ring buffer y and OUT2 are compared **bit for
  bit** with a numpy model, over the whole run from release. Each window is checked for zero mean, and y²/Σy² is
  compared with |⟨b|v⟩|².

  | scenario | max probability error |
  |---|---|
  | ψ in B, in C (digital loop) and in A | ≤ 2.5·10⁻⁵ |
  | orthogonality tests (prep B₃, measure B and C) | ≤ 1.2·10⁻⁵ |
  | optics model in the loop (50 kHz high-pass + IM sine response), no corrections | 1.5·10⁻³ (reported) |
  | the same, with arcsin table + pre-emphasis | **2.9·10⁻⁵** |

  Hold (zeros within 3 cycles, a new frame 0 on release, OUT2 dark until valid, HOLD_CNT), the triangle scan
  (alternating signs, one level per frame), the in_delay measurement from a raw capture, the raw capture of IN2
  (OUT2 looped back in the testbench) and the ring buffer across repeated freezes (every slot holds a complete
  capture, y = MAC(a), and RING_CNT points at the newest, in order) are tested as well, and so is IN_OFF: with an
  ADC offset injected in the testbench and the same value in IN_OFF, the raw capture and a equal those without
  offset bit for bit, also with adc_neg. The click tagger sees OUT2 looped back into IN2: its tags (frame, sample
  and all six samples xp..xe) equal `h33_tags.emulate` tag for tag at four settings, among them negative polarity
  and a hold-off that delays clicks; clearing and disabling work. A longer run (build 10) writes more than a ringful
  of tags, 6 100 of them 2 samples after the one before (OUT2's template alternates in sign, threshold = re-arm
  level = 1): the slots on both sides of 0x80000 and across the wrap from 8191 to 0 hold the model's tags.
* **Tags on the host (`test_tag_fit.py`, numpy only).** Synthetic stretched pulses through `emulate` and the 4-word
  format: one tag per pulse, the template fit against linear interpolation (table in
  [Arrival time](#arrival-time-of-a-click)), the fitted heights, the template as a parameter, 2-word tags and old
  saved arrays (decode, `crossing_time`, `fit_time` refusing them), and the `Receiver` on a 4-word and an old
  2-word stream over a local TCP connection, with markers and the data split anywhere.

**Not covered by simulation:**

* the real ADC/DAC interface timing (it copies Red Pitaya's design);
* the PLL (the stub passes the clock through);
* the block design;
* timing closure at 125 MHz.

## Hardware test

`sw/h33_hwtest.py` runs on the board (see its docstring) with OUT1 cabled to IN1 and OUT2 to IN2. For build 10
(4-word tags) the test adds two checks to build 9's tagger checks:
- each tag's six samples equal the raw capture's samples around the crossing;
- after the throughput run, the whole ring holds 8192 consecutive frames in slot order. This covers both address
  regions, and slots 4095 and 4096 read word by word equal the block read.

It also prints a template fit that uses the loopback pulse as its own template.

**Result for build 10 (11 Dec): 54 of 54 checks pass**, in three runs in a row (`out/hwtest23.log`–`hwtest25.log`).
The bench is an unmodified STEMlab 125-14 with 50 Ω terminations and LV (±1 V) inputs.
- The six samples of every tag are within 6 codes of the raw capture (tolerance 73).
- The template fit scatters by 0.020–0.023 ns RMS on the loopback pulse. That is the noise alone, since the pulse
  comes at the same phase in every frame.
- The board reads 9.99·10⁵ tags per second with none lost.

Build 9 (IN_OFF and the click tagger, 10 Dec) passed **52 of 52** on the same bench, in three runs in a row
(`out/hwtest20.log`–`hwtest22.log`). Build 6 (no tagger)
passed its 43 checks three times on the same bench (8 Dec, `out/hwtest15.log`–`hwtest17.log`), build 5 (no IN_OFF)
its 41 (`out/hwtest11.log`–`hwtest13.log`), and once unterminated on HV (7 Dec, `out/hwtest4.log`); the HV figures
are in brackets.

* **Digital, exact:** register read-back (IN_OFF included); frame rate 1.00000 MHz; hold; ring y = MAC(a) bit for bit in contexts A, B
  and C and for the orthogonality preparations; bypass y = a; no clipped or late windows; a raw capture armed while
  held waits for the release.
* **Waveforms through the cable**, against each path's response measured one DAC sample at a time at all 100 window
  positions (the same response at every position is itself a playback check: median deviation 0.6 % on OUT1 and
  OUT2), at ½ of full scale [¼]: ψ with compensation 1.0 % RMS [3.2 %], y on OUT2 1.2 % [4.1 %], the triangle scan
  1.0 % [4.4 %], the arcsin table 0.8 % [5.0 %] (against 32 % without it), the pre-emphasis 1.00 × the predicted
  change [0.96], DAC → ADC linearity 0.07 % [0.11 %], OUT2 dark in acquire mode.
* **Levels.** A full-scale DAC code arrives at 0.975 of the LV ADC range (so the terminations did not halve the
  voltage the way a 50 Ω source would), and a 4-sample pulse overshoots by ~30 %: **full scale clips the ADC**. The
  waveform checks therefore run at ½ of full scale (`--linear`, default 0.5; 0.25 for the unterminated HV cabling).
* **How the responses are measured.** One full-scale sample (an 8 ns full swing) is slightly slew-limited: a model
  built from it misses ψ by 5.7 %, one built from ¼-scale samples by 1.2 %. The ADC baseline also wanders by a few
  LSB between captures, which is 1.5 % of a response's area per LSB. So each position is measured with +¼ and −¼ of
  full scale and the response is half the difference; the part of the response even in the sign is 1–2 %.
* **IN1 offset (IN_OFF).** The ADC's DC offset enters every bin, because the 5 input taps do not sum to zero: it is
  ~2 % of a full-scale bin and grows as the signal shrinks (3·10⁻² in p at ¼ scale). `measure_in_offset()` reads it
  with OUT1 dark (−168 codes in build 6's runs; −186 earlier the same day, so it drifts and should be measured
  again at each calibration), and after it IN1 reads −0.6 to −2.0 codes when dark. **IN1's level depends on whether
  OUT2 plays:** about +4 to +7 codes as soon as OUT2 plays anything, from 0.3 % to 90 % of full scale alike, so it is
  the DAC's switching data lines, not its signal. In the experiment OUT2 always plays y, so measure the offset with
  OUT2 running (as the driver does).
* **Probabilities for ψ**, from IN1's bins (not the optics): max |p − p_th| 6.0·10⁻³ at the best in_delay (build 5:
  0.8–0.9·10⁻², HV: 0.1–0.28); 1.1–1.3·10⁻² in B and C at the measured in_delay, 2.5·10⁻² in A. What is left is
  crosstalk between neighbouring bins, which the crosstalk calibration of `fpga-design.md` §2 removes.
* **Click tagger**, with OUT2 → IN2 as the click signal (every output pulse above the threshold is a "click" at a
  known time): one pulse per frame gives exactly one tag per frame in ~2 100 consecutive frames, all at the frame
  sample the raw capture shows, with xa < threshold ≤ xb; ψ in context B gives 6 clicks per frame at the raw
  capture's 6 frame samples, for positive and for negative pulses; a hold-off of 200 samples leaves a click in
  every second frame; `measure_tag_delay` finds bin 0; a block read of the ring equals word-by-word reads. The
  board reads 10⁶ tags per second without loss. One lesson for the real detector: a re-arm level that a pulse's
  tail or a gap between pulses just touches makes extra clicks in a few frames (2 in 451 in a first version of
  this test), so place both levels well clear of the pulse's plateaus.
* **The unterminated HV cabling (7 Dec), not the FPGA:** an unterminated coax into the 1 MΩ input rings at ~16 MHz
  with ~2–3× overshoot, and bins swinging between ±full scale then respond nonlinearly: ψ is 45 % RMS off the
  small-signal prediction at full scale, 8 % at half, 3 % at a quarter. The stock Red Pitaya image replaying the same
  DAC window does the same (27 %), and OUT2 on or off changes IN1 by 0.4 % (no crosstalk). With the terminations the
  ringing is gone.
* **Pre-emphasis level:** the leak `acc >>> pre_leak` rounds down, so with a zero-mean window the integrator settles
  anywhere in [0, 2^leak) after a drift of some ms: a DC offset of up to k·2^leak/2²⁴ DAC codes (≈165 codes at
  τ = 3.18 µs). The AC-coupled modulators block it; it takes some of the DAC headroom.
* Two bugs were found on hardware and fixed: the last sample (k = 99) of every window was dropped (the default
  template never used it in simulation), and a raw capture's done flag survived into the next capture. Both are now
  covered by simulation.

## NCHV test (ideal modulators and detector)

`sw/h33_nchv.py` runs the whole experiment on the loopback, with the cables standing in for ideal modulators and
an ideal detector: IN1 sees the field of the prepared pulses (IM1 + homodyne), and IN2 sees the field of the output
pulses (IM2 + photodetector), whose click probability for outcome j is b_j²/Σb² over the context's 20 bins. It
evaluates the inequality of the Perkel paper (Eq. (2) of arXiv:2208.07794) for the exclusivity graph of H33:

S − D ≤ α = 2 (NCHV), quantum S = 3, D = 0, where

* **S** = Σ P(1|i) over the 33 events: ψ prepared and measured in A, B and C (9 + 12 + 12 events);
* **D** = Σ P(1|i)·P(1|j, i=1) over the **432 orthogonal pairs** (36 in A, 66 in B, 66 in C, 72 A–B, 72 A–C,
  120 B–C), which punishes every deviation from ideal orthogonality. P(1|j, i=1) is measured by preparing event i's
  ray and measuring j's context: 33 rays × 3 contexts. Each pair counts the mean of its two orders, as in the
  Perkel analysis; the larger order ("max order") is reported as well.

Both outputs run at ½ of full scale (full scale clips the LV ADC), with compensation pulses on and no arcsin table
or pre-emphasis (an ideal modulator is linear and DC-coupled). Readout "y" uses the FPGA's output amplitudes (an
ideal OUT2), "IN2" the bins of OUT2 seen on IN2 (the whole analog chain). Results on 8 Dec, three runs
(`nchv.log`; they agree within 1·10⁻⁴, and build 9 gives the same on 10 Dec):

| | S | D (max order) | mean / max P(1\|j, i=1) | **S − D** |
|---|---|---|---|---|
| as built, readout y | 2.9909 | 0.0124 (0.0214) | 0.032 % / 0.59 % | **2.9784** |
| as built, readout IN2 | 2.9908 | 0.0119 (0.0204) | 0.031 % / 0.44 % | **2.9790** |
| crosstalk-corrected, readout y | 2.9999 | 0.0003 (0.0006) | 0.001 % / 0.01 % | **2.9996** |
| crosstalk-corrected, readout IN2 | 3.0000 | 0.0002 (0.0004) | 0.001 % / 0.01 % | **2.9998** |

* **As built** the violation is already 0.98 above the NCHV bound. S loses 0.009, almost all in B and C (0.996 each),
  and D is 0.012, spread over all pair classes. Both come from crosstalk between neighbouring bins on IN1: a single
  bin leaks up to 8 % of its amplitude into its neighbour's a (the OUT1 → IN1 response is longer than a bin).
* **Crosstalk calibration** (`--xtalk`, `fpga-design.md` §2): X (OUT1 bins → a) is measured one bin at a time with
  ± pairs, Y (y → IN2 bins) by regressing the IN2 bins on y in bypass mode, and the matrices are loaded as
  Y⁻¹ U X⁻¹. Y is close to the identity (off-diagonal ≤ 1.1 %); X carries the 8 %. The calibration uses single
  bins, not the test states. Measured once and reused in a later run (`--xtalk-from`), it gives the same result.
* What the loopback does not include: the modulators' extinction ratio and drift, the homodyne's and the SNSPD's
  noise and efficiency, and finite statistics (the probabilities here are from frame-averaged amplitudes, 64 frames
  per setting and readout).

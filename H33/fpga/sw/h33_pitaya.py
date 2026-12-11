"""Python driver for the H33 FPGA image on a Red Pitaya STEMlab 125-14 Gen 1.

Runs on the Red Pitaya (Linux, as root) and talks to the FPGA registers through /dev/mem at 0x40000000.
The register map is documented in H33/fpga/README.md and implemented in rtl/h33_core.v.

    from h33_pitaya import H33Pitaya
    rp = H33Pitaya()                              # maps /dev/mem; the FPGA starts in hold
    rp.load_realization("H33_alt_balanced.npz")   # contexts A, B, C into matrix slots 0, 1, 2
    rp.set_timing(in_delay=25 + 7 + 12)           # OUT1 data start + core pipeline + measured external delay
    rp.start()
    rp.measure_in_offset()                        # IN1's DC offset, from frames with OUT1 dark
    rp.prepare("psi")                             # or ("B", 3), or any 20-vector
    rp.interferometer("B")
    rp.start()                                    # release the soft hold
    a, y = rp.capture(100)                        # last 100 frames of input amplitudes a and outputs y
    rp.set_tagger(level=800)                      # IN2 = the SNSPD's pulses: time-tag every threshold crossing
    tags, lost = rp.read_tags()                   # or stream them to a workstation: h33_tags.py

Fixed point (all integer, see README): amplitudes are signed 16 bit with +-32767 = DAC full scale; ADC/DAC codes are
signed 14 bit; a = 18 bit; matrix coefficients 18 bit, scaled by a power of two per matrix.
"""
import math, mmap, os, struct, time
import numpy as np
import h33_tags
from h33_tags import NTAGS, TAG_WORDS

BASE, SIZE = 0x4000_0000, 0x10_0000
R = dict(ID=0x000, CTRL=0x004, STATUS=0x008, HOLD_CNT=0x00C, FRAME_CNT=0x010, CLIP1=0x014, CLIP2=0x018,
         LATE1=0x01C, SYNC=0x020, IN_DELAY=0x024, OUT_OFF=0x028, LATE2=0x02C, TPL_OUT=0x030, TPL_IN=0x044,
         NCOMP=0x058, SHIFTS=0x05C, TRI_LEVEL=0x060, SEL=0x064, TRI_STEP=0x06C, TRI_AMP=0x070, PRE_K1=0x074,
         PRE_K2=0x078, PRE_LEAK=0x07C, CAP=0x080, RING_CNT=0x084, CNT_CLR=0x088, CAP_CNT=0x08C, IN_OFF=0x090,
         TAG_CTRL=0x094, TAG_THR=0x098, TAG_CNT=0x09C)
MAT, PREP, LUT1, LUT2, RING_A, RING_Y, RAW = 0x10000, 0x20000, 0x30000, 0x40000, 0x50000, 0x58000, 0x60000
TAGS = 0x70000                   # ring of NTAGS click tags, TAG_WORDS words each (0x70000-0x8FFFF)
ID_VALUE = 0x4833_0004
CTRL_BITS = dict(soft_hold=0, tri1=3, tri2=4, comp1=5, comp2=6, pre1=7, pre2=8, lut1=9, lut2=10, adc_neg=11,
                 dac1_neg=12, dac2_neg=13, raw_in2=14)
MODES = dict(run=0, bypass=1, acquire=2)
FS_AMP, FS_A, FS_DAC = 32767, 131071, 8191
T_SAMPLE = 8e-9
NBINS, FRAME = 20, 125
PIPE = 7          # samples from an OUT1 window sample to the matching IN1 sample inside h33_core (6 out, 1 in);
                  # the top-level registers, converters, cables and detector add to this: measure with capture_raw


class DevMem:
    """Register access through /dev/mem (needs root on the Red Pitaya)."""

    def __init__(self, base=BASE, size=SIZE):
        self.fd = os.open("/dev/mem", os.O_RDWR | os.O_SYNC)
        self.m = mmap.mmap(self.fd, size, mmap.MAP_SHARED, mmap.PROT_READ | mmap.PROT_WRITE, offset=base)

    def write32(self, addr, value):
        self.m[addr:addr + 4] = struct.pack("<I", value & 0xFFFF_FFFF)

    def read32(self, addr):
        return struct.unpack("<I", self.m[addr:addr + 4])[0]

    def read_block(self, addr, n):
        """n consecutive 32-bit words in one copy (for memories whose reads have no side effect)."""
        return np.frombuffer(self.m, dtype="<u4", count=n, offset=addr).copy()


class Recorder:
    """Records register writes instead of touching hardware (used to drive the HDL testbench)."""

    def __init__(self):
        self.mem, self.log = {R["ID"]: ID_VALUE, R["CTRL"]: 1}, []

    def write32(self, addr, value):
        self.mem[addr] = value & 0xFFFF_FFFF
        self.log.append((addr, value & 0xFFFF_FFFF))

    def read32(self, addr):
        return self.mem.get(addr, 0)

    def read_block(self, addr, n):
        return np.array([self.read32(addr + 4 * i) for i in range(n)], dtype=np.uint32)


def s(v, bits):
    """Two's complement field of `bits` bits."""
    return int(v) & ((1 << bits) - 1)


def signed(v, bits):
    v &= (1 << bits) - 1
    return v - (1 << bits) if v >> (bits - 1) else v


class H33Pitaya:
    def __init__(self, backend=None, check_id=True):
        self.io = backend if backend is not None else DevMem()
        if check_id and self.io.read32(R["ID"]) != ID_VALUE:
            raise RuntimeError(f"FPGA ID {self.io.read32(R['ID']):#010x}, expected {ID_VALUE:#010x}: "
                               "is the H33 bitstream loaded (fpgautil -b h33.bit.bin)?")
        self.slot_shift = [16, 16, 16, 16]     # coefficient = U * 2^shift, per matrix slot
        self.contexts = {}                     # name -> slot
        self.realization = None
        self.ctx_slot = 0
        self.tpl_out_shape = [1, 1, 1, 1, 0]   # 4 + 1 samples
        self.tpl_in_shape = [1, 1, 1, 1, 0]
        self.a_target = 117_960                # |a|_2 aimed at (fits 18 bit even if one bin carries it all)
        self.loop_gain = None                  # a_i per (amp_i * sum_s w_s / 2^15 / 2^a_shift), from calibration
        self.prep_amps = None
        self.a_shift, self.alpha = 13, 0.5
        self.out_gain = 1.0                    # < 1 leaves DAC headroom for the pre-emphasis
        self.pre_on = {1: False, 2: False}
        self._tag_rd = 0                       # number of the next tag to read (as TAG_CNT counts them)

    # ------------------------------------------------------------------ low level
    def w(self, name, value):
        self.io.write32(R[name], value)

    def r(self, name):
        return self.io.read32(R[name])

    def _ctrl(self, **bits):
        v = self.r("CTRL")
        for k, on in bits.items():
            if k == "mode":
                v = (v & ~0b110) | (MODES[on] << 1)
            else:
                v = v | (1 << CTRL_BITS[k]) if on else v & ~(1 << CTRL_BITS[k])
        self.w("CTRL", v)

    # ------------------------------------------------------------------ run control
    def start(self):
        """Release the soft hold (DIO1_P can still hold)."""
        self._ctrl(soft_hold=False)

    def stop(self):
        self._ctrl(soft_hold=True)

    def hold(self, on=True):
        self._ctrl(soft_hold=on)

    def mode(self, name):
        """'run' (y = U a), 'bypass' (y = a), 'acquire' (OUT2 dark, a recorded)."""
        self._ctrl(mode=name)

    def hold_status(self):
        st = self.r("STATUS")
        return dict(dio1_p=bool(st & 1), hold=bool(st & 2), pll_locked=bool(st & 4), hold_events=self.r("HOLD_CNT"))

    def status(self):
        return dict(**self.hold_status(), frames=self.r("FRAME_CNT"), clip1=self.r("CLIP1"), clip2=self.r("CLIP2"),
                    late1=self.r("LATE1"), late2=self.r("LATE2"), captured=self.r("RING_CNT"))

    def clear_counters(self):
        self.w("CNT_CLR", 1)

    # ------------------------------------------------------------------ timing
    def set_timing(self, in_delay=None, out1_off=0, out2_off=None, sync_off=25, sync_width=8,
                   tpl_out=None, tpl_in=None):
        """Frame sample (0..124) at which the input bins start, OUT1's window starts (its data start 25 samples
        later), OUT2's window starts, and the DIO0_P sync rises. out2_off=None picks the earliest phase after y is
        ready. Templates are 5 weights in [-1, 1] per bin (default 4 on, 1 off). The default in_delay assumes no
        delay outside the FPGA; add the measured cable/detector delay in samples (see capture_raw)."""
        if in_delay is None:
            in_delay = (out1_off + 25 + PIPE) % FRAME
        if tpl_out is not None:
            self.tpl_out_shape = list(tpl_out)
        if tpl_in is not None:
            self.tpl_in_shape = list(tpl_in)
        if out2_off is None:
            out2_off = self.suggest_out2_offset(in_delay)
        self.timing = dict(in_delay=in_delay, out1_off=out1_off, out2_off=out2_off)
        self.w("IN_DELAY", in_delay)
        self.w("OUT_OFF", out1_off | (out2_off << 8))
        self.w("SYNC", sync_off | (sync_width << 8))
        self._write_tpl_out()
        self._write_tpl_in()

    def _write_tpl_out(self):
        for k, t in enumerate(self.tpl_out_shape):
            self.io.write32(R["TPL_OUT"] + 4 * k, s(round(t * self.out_gain * FS_AMP), 16))

    @staticmethod
    def suggest_out2_offset(in_delay, margin=4):
        """y is ready about 110 cycles after the input bins start (100 samples + 10 pipeline); the OUT2 engine
        takes ~108 more."""
        return (in_delay + 100 + 10 + 108 + margin) % FRAME

    def _write_tpl_in(self):
        for k, t in enumerate(self.tpl_in_shape):
            self.io.write32(R["TPL_IN"] + 4 * k, s(round(t * self.alpha * FS_AMP), 16))

    # ------------------------------------------------------------------ realization, preparation, context
    def load_realization(self, path, names=("A", "B", "C")):
        z = np.load(path)
        self.realization = dict(state=z["state"], bases=z["bases"])
        for slot, (name, U) in enumerate(zip(names, z["bases"])):
            self.load_matrix(slot, U)
            self.contexts[name] = slot

    def load_matrix(self, slot, U):
        """Write a real 20x20 matrix (rows = output bins) to slot 0..3, scaled by the largest power of two that
        keeps every coefficient within 18 bits."""
        U = np.asarray(U, dtype=float)
        sh = int(math.floor(math.log2(FS_A / np.abs(U).max())))
        self.slot_shift[slot] = sh
        C = np.round(U * 2.0 ** sh).astype(int)
        for j in range(NBINS):
            for i in range(NBINS):
                self.io.write32(MAT + (slot << 12) + (j << 7) + (i << 2), s(C[j, i], 18))
        if slot == self.ctx_slot:
            self._write_shifts()

    def interferometer(self, ctx):
        """Select the measured context by name ('A', 'B', 'C') or slot number; effective from the next capture."""
        self.ctx_slot = self.contexts[ctx] if isinstance(ctx, str) else int(ctx)
        self._write_shifts()
        self.w("SEL", self.ctx_slot | (self.prep_slot_sel() << 8))

    def prep_slot_sel(self):
        return 0

    def prepare(self, what):
        """'psi', (context, row) for a basis vector, or a 20-vector of real amplitudes. The vector is scaled so that
        its largest |entry| is DAC full scale, and the input gain is reset so that |a|_2 stays at a_target."""
        if isinstance(what, str) and what == "psi":
            v = self.realization["state"]
        elif isinstance(what, tuple):
            ctx, row = what
            v = self.realization["bases"][self.contexts[ctx]][row]
        else:
            v = np.asarray(what, dtype=float)
        v = np.asarray(v, dtype=float)
        amps = np.round(v / np.abs(v).max() * FS_AMP).astype(int)
        self.prep_amps = amps
        for i, a in enumerate(amps):
            self.io.write32(PREP + (i << 2), s(a, 16))
        self._set_input_gain()
        return amps

    # ------------------------------------------------------------------ gains
    def nominal_loop_gain(self):
        """a_i per amp_i (for alpha = 1, a_shift = 0) for a perfect digital loopback OUT1 -> IN1 with the LUT off."""
        return sum(to * ti for to, ti in zip(self.tpl_out_shape, self.tpl_in_shape)) * self.out_gain * FS_AMP / 4.0

    def calibrate_input(self, frames=64):
        """Measure the loop gain OUT1 -> IN1 from the ring buffer (run the current prep for a few frames first)."""
        a, _ = self.capture(frames)
        num = float(np.sqrt((a.astype(float) ** 2).sum(1)).mean())
        den = float(np.sqrt((self.prep_amps.astype(float) ** 2).sum())) * self.alpha * 2.0 ** -self.a_shift
        self.loop_gain = num / den
        self._set_input_gain()
        return self.loop_gain

    def _set_input_gain(self):
        g = self.loop_gain if self.loop_gain is not None else self.nominal_loop_gain()
        norm = float(np.sqrt((self.prep_amps.astype(float) ** 2).sum())) if self.prep_amps is not None else FS_AMP
        need = self.a_target / (g * norm)                  # alpha * 2^-a_shift
        self.a_shift = max(0, min(31, math.floor(math.log2(1.0 / need))))
        self.alpha = need * 2.0 ** self.a_shift            # in (0.5, 1]
        self._write_tpl_in()
        self._write_shifts()

    def _write_shifts(self):
        # |y|_2 = |a|_2 <= a_target, so a single output never exceeds a_target * 2^(slot_shift - y_shift)
        y_shift = self.slot_shift[self.ctx_slot] + max(0, math.ceil(math.log2(self.a_target / FS_AMP)))
        self.y_shift = y_shift
        self.w("SHIFTS", self.a_shift | (y_shift << 8))

    # ------------------------------------------------------------------ output corrections
    def set_lut(self, ch, vpi=3.0, v_fs=0.5, enable=True):
        """Arcsin predistortion for an IM at null bias: field ~ sin(pi V / 2 Vpi). Full-scale amplitude maps to the
        DAC full-scale voltage v_fs (about 0.5 V into 50 Ohm); amplitude f in [0, 1] maps to the voltage whose field
        is f times the full-scale field."""
        x = math.pi * v_fs / (2 * vpi)
        f = np.arange(8192) / 8191.0
        table = np.round(np.arcsin(f * math.sin(x)) / x * FS_DAC).astype(int)
        self.write_lut(ch, table, enable)
        return table

    def write_lut(self, ch, table, enable=True):
        base = LUT1 if ch == 1 else LUT2
        for i, t in enumerate(np.asarray(table, dtype=int)):
            self.io.write32(base + (i << 2), int(t) & 0x1FFF)
        self._ctrl(**{f"lut{ch}": enable})

    def set_dc_balance(self, ch, n_comp=4, enable=True, preemphasis_tau=None, leak_shift=16, headroom=0.95):
        """Compensation pulses in the n_comp bins before the data; pre-emphasis for an AC coupling with time
        constant preemphasis_tau (s), or None for off. The leak keeps the pre-emphasis integrator bounded."""
        v = self.r("NCOMP")
        v = (v & ~0x7) | n_comp if ch == 1 else (v & ~0x700) | (n_comp << 8)
        self.w("NCOMP", v)
        if preemphasis_tau:
            k = round(2 ** 24 * T_SAMPLE / preemphasis_tau)
            if not 0 < k < 2 ** 17:                  # PRE_K is signed 18 bit: a larger k would act as a negative gain
                raise ValueError(f"preemphasis_tau {preemphasis_tau:.3g} s is outside the core's range: at least "
                                 f"{2 ** 24 * T_SAMPLE / (2 ** 17 - 1):.4g} s")
            self.w(f"PRE_K{ch}", k)
            self.w("PRE_LEAK", leak_shift)
        self._ctrl(**{f"comp{ch}": enable, f"pre{ch}": bool(preemphasis_tau)})
        # the pre-emphasis adds up to a few % of full scale: scale the pulses (both outputs share the template)
        self.pre_on[ch] = bool(preemphasis_tau)
        self.out_gain = headroom if any(self.pre_on.values()) else 1.0
        self._write_tpl_out()
        self._set_input_gain()

    def set_signs(self, adc_neg=False, dac1_neg=False, dac2_neg=False):
        """Flip the sign of IN1, OUT1 or OUT2 (e.g. to match the IM bias side or an inverting amplifier). IN1 is
        negated (-x, -8192 -> 8191); an output code is inverted bit by bit (-v - 1), which mirrors the DAC exactly
        about its mid-scale."""
        self._ctrl(adc_neg=adc_neg, dac1_neg=dac1_neg, dac2_neg=dac2_neg)

    # ------------------------------------------------------------------ input offset
    def set_in_offset(self, code):
        """IN1 offset in ADC codes (signed 14 bit), subtracted from every IN1 sample before adc_neg, the raw capture
        and the bins."""
        code = int(round(code))
        if not -8192 <= code <= 8191:
            raise ValueError(f"IN1 offset {code} is outside 14 bits")
        self.w("IN_OFF", s(code, 14))

    def in_offset(self):
        return signed(self.r("IN_OFF"), 14)

    def measure_in_offset(self, frames=16, apply=True):
        """Measure IN1's DC offset with OUT1 dark (prep slot 0 and the triangle off for the moment) and, with
        apply, write it to IN_OFF. The system must be running (a raw capture needs frames). Returns the offset in
        ADC codes (as received, before adc_neg) and the RMS noise of a sample."""
        prep = [self.io.read32(PREP + (i << 2)) for i in range(NBINS)]
        ctrl = self.r("CTRL")
        self._ctrl(tri1=False)
        for i in range(NBINS):
            self.io.write32(PREP + (i << 2), 0)
        self.w("IN_OFF", 0)
        time.sleep(1e-3)                         # the pre-emphasis integrator, if on, decays meanwhile
        try:
            raw = self.capture_raw(frames, ch=1).astype(float)
        finally:
            for i, v in enumerate(prep):
                self.io.write32(PREP + (i << 2), v)
            self.w("CTRL", (self.r("CTRL") & ~(1 << CTRL_BITS["tri1"])) | (ctrl & (1 << CTRL_BITS["tri1"])))
        off = raw.mean() * (-1 if ctrl >> CTRL_BITS["adc_neg"] & 1 else 1)
        if apply:
            self.set_in_offset(off)
        return off, float(raw.std())

    # ------------------------------------------------------------------ click tagger on IN2
    def set_tagger(self, level, rearm_level=None, baseline=0, negative=False, holdoff=0, enable=True, clear=True):
        """Time-tag IN2: a click is the first sample at or above baseline + level (ADC codes) after a sample below
        baseline + rearm_level (default level / 2); the `holdoff` samples (0..255) after a click cannot click.
        negative=True is for negative-going pulses: level and rearm_level then count downwards from the baseline.
        baseline is IN2's level without pulses, as a raw capture shows it (in2_baseline()). clear restarts the
        tag count."""
        if rearm_level is None:
            rearm_level = level / 2
        b = -baseline if negative else baseline
        thr, rearm = int(round(b + level)), int(round(b + rearm_level))
        if not (-8192 <= rearm <= 8191 and -8192 <= thr <= 8191 and 0 <= holdoff <= 255):
            raise ValueError(f"tagger settings out of range: threshold {thr}, re-arm {rearm}, hold-off {holdoff}")
        self.w("TAG_CTRL", 0)                                   # off while the levels change
        self.w("TAG_THR", s(thr, 14) | (s(rearm, 14) << 16))
        ctrl = (1 if enable else 0) | (2 if negative else 0) | (holdoff << 8)
        if clear:
            self.w("TAG_CTRL", ctrl | 4)
            self._tag_rd = 0
        else:
            self.w("TAG_CTRL", ctrl)

    def tagger_enable(self, on=True):
        self.w("TAG_CTRL", (self.r("TAG_CTRL") & ~1) | (1 if on else 0))

    def tagger_settings(self):
        c, t = self.r("TAG_CTRL"), self.r("TAG_THR")
        return dict(enabled=bool(c & 1), negative=bool(c & 2), holdoff=(c >> 8) & 0xFF, threshold=signed(t, 14),
                    rearm=signed(t >> 16, 14), id=self.r("ID"), frame_samples=FRAME, sample_ns=T_SAMPLE * 1e9,
                    words_per_tag=TAG_WORDS)

    def tag_count(self):
        """Clicks tagged since the count was last cleared (modulo 2^32)."""
        return self.r("TAG_CNT")

    def skip_tags(self):
        """Forget the tags not read yet: the next read_tags starts with the clicks from now on."""
        self._tag_rd = self.r("TAG_CNT")

    def read_tag_words(self, guard=64):
        """The tags written since the last call, as the ring's raw words (TAG_WORDS per tag, see h33_tags.py), and the
        number of tags lost because the ring (NTAGS) was overwritten before they were read. Call it more often
        than NTAGS / click rate."""
        n = self.r("TAG_CNT")
        new = (n - self._tag_rd) & 0xFFFF_FFFF
        lost = 0
        if new > NTAGS - guard:                       # the oldest ones are gone, or about to be overwritten
            lost = new - (NTAGS - guard)
            self._tag_rd = (self._tag_rd + lost) & 0xFFFF_FFFF
            new -= lost
        if new == 0:
            return np.zeros(0, dtype=np.uint32), lost
        first = self._tag_rd % NTAGS
        k = min(new, NTAGS - first)
        parts = [self.io.read_block(TAGS + 4 * TAG_WORDS * first, TAG_WORDS * k)]
        if new > k:
            parts.append(self.io.read_block(TAGS, TAG_WORDS * (new - k)))
        words = np.concatenate(parts)
        over = ((self.r("TAG_CNT") - self._tag_rd) & 0xFFFF_FFFF) - NTAGS     # overwritten while they were read
        if over > 0:
            over = min(over + 1, new)
            words, lost = words[TAG_WORDS * over:], lost + over
        self._tag_rd = n
        return words, lost

    def read_tags(self):
        """The clicks since the last call: a structured array (frame, sample and the samples xa, xb, xc, xd, xp, xe;
        see h33_tags.py), and the number of tags lost."""
        words, lost = self.read_tag_words()
        return h33_tags.decode(words)[0], lost

    def in2_baseline(self, frames=16):
        """Mean and RMS of IN2 over `frames` frames of a raw capture (meaningful as a baseline when no pulses
        arrive, or when they are sparse)."""
        raw = self.capture_raw(frames, ch=2).astype(float)
        return float(np.median(raw)), float(raw.std())

    def measure_tag_delay(self, seconds=0.05):
        """Frame sample at which the clicks of output bin 0 start: read the tags of `seconds`, and return the most
        frequent frame sample and the histogram over the 125 frame samples. Prepare one strong pulse in bin 0 of
        OUT2 first (bypass mode and a single-bin preparation), so that almost all clicks belong to that bin."""
        self.skip_tags()
        hist = np.zeros(FRAME, dtype=np.int64)
        t_end = time.time() + seconds
        while time.time() < t_end:
            tags, _ = self.read_tags()
            hist += h33_tags.sample_histogram(tags)
            time.sleep(1e-3)
        if hist.sum() == 0:
            raise RuntimeError("no clicks: check the threshold (set_tagger) and that the system is running")
        return int(np.argmax(hist)), hist

    # ------------------------------------------------------------------ test waveform
    def triangle(self, out1=True, out2=False, period_frames=1000, amplitude=1.0):
        """Bin i plays (-1)^i L(n); L steps once per frame through a triangle from -A to +A and back."""
        amp = round(amplitude * FS_AMP)
        self.w("TRI_AMP", amp)
        self.w("TRI_STEP", max(1, round(4 * amp / period_frames)))
        self._ctrl(tri1=out1, tri2=out2)

    # ------------------------------------------------------------------ capture
    def capture(self, frames=64, settle=2e-4):
        """The last `frames` (<= 64) frames of a (18 bit) and y (16 bit) from the ring buffer, oldest first.
        Waits `settle` seconds first (200 frames), so that every frame returned was taken after the caller's last
        change of preparation, context or timing, and after the previous capture's freeze."""
        frames = min(frames, 64)
        time.sleep(settle)
        cap = self.r("CAP")
        self.w("CAP", (cap & 0xF00) | 0b10)                  # freeze: no new captures enter the ring
        time.sleep(1e-5)                                      # the capture in progress completes within 2 frames
        n = self.r("RING_CNT")
        a = np.zeros((frames, NBINS), dtype=np.int64)
        y = np.zeros((frames, NBINS), dtype=np.int64)
        for f in range(frames):
            slot = (n - frames + f) % 64
            for i in range(NBINS):
                a[f, i] = signed(self.io.read32(RING_A + (slot << 7) + (i << 2)), 18)
                y[f, i] = signed(self.io.read32(RING_Y + (slot << 7) + (i << 2)), 16)
        self.w("CAP", cap & 0xF00)                           # unfreeze
        return a, y

    @staticmethod
    def onset(raw, frac=0.5):
        """First frame sample at which the frame-averaged |IN1| reaches `frac` of its maximum."""
        m = np.abs(np.asarray(raw, dtype=float)).mean(0)
        return int(np.argmax(m >= frac * m.max()))

    def measure_in_delay(self, frames=8):
        """Play a single pulse in bin 0 on OUT1, find where it arrives on IN1 (raw capture), and set in_delay to
        that frame sample. The compensation pulse is below the threshold (it is spread over 4 bins). Restores the
        previous preparation afterwards."""
        keep = self.prep_amps
        self.prepare(np.eye(NBINS)[0])
        time.sleep(1e-3)
        d = self.onset(self.capture_raw(frames))
        self.set_timing(in_delay=d, out1_off=self.timing["out1_off"])
        if keep is not None:
            self.prepare(keep / FS_AMP)
        return d

    def capture_raw(self, frames=1, timeout=1.0, ch=1):
        """Raw samples (14 bit) of the next `frames` (<= 16) frames, shape (frames, 125). ch=1: IN1 as integrated
        (after IN_OFF and adc_neg); ch=2: IN2 as received (a test input, e.g. OUT2 looped back)."""
        frames = max(1, min(frames, 16))
        self._ctrl(raw_in2=(ch == 2))
        self.w("CAP", ((frames - 1) << 8) | 1)
        t0 = time.time()
        while not (self.r("CAP") & 0b100):
            if time.time() - t0 > timeout:
                raise TimeoutError("raw capture did not finish (is the system held?)")
            time.sleep(1e-3)
        out = np.zeros((frames, FRAME), dtype=np.int64)
        for f in range(frames):
            for k in range(FRAME):
                out[f, k] = signed(self.io.read32(RAW + (f << 9) + (k << 2)), 14)
        return out


if __name__ == "__main__":
    rp = H33Pitaya()
    print(f"ID {rp.r('ID'):#010x}", rp.status())

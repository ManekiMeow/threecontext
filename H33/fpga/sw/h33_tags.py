"""Click tags of the H33 image (the IN2 tagger, rtl/h33_tag.v): decoding, a stream server for the Red Pitaya and a
receiver for a workstation. Needs numpy only (and h33_pitaya on the board).

The tagger is set up on the board first (H33Pitaya.set_tagger). Then, on the workstation, either

    python h33_tags.py receive --ssh root@rp-xxxxxx.local [--seconds 5] [--start S0] [--out tags.npz]

which starts the server on the board through ssh and reads its output (nothing but ssh needs to pass the network;
`ssh root@rp-xxxxxx.local` must work without a password prompt), or, with a TCP server started on the board,

    python3 h33_tags.py serve [--port 5533]                 (on the Red Pitaya, as root)
    python h33_tags.py receive rp-xxxxxx.local [--port 5533] ...

The stream is the same either way: one line of JSON (the tagger's settings), then 8-byte records, two little-endian
32-bit words each, exactly as the FPGA stores them:

    word 0: [6:0] frame sample (0..124) of the first sample at or above the threshold, [31:7] frame number
            (low 25 bits of FRAME_CNT; a frame is 1 us, so it wraps every 33.5 s: unwrap_frames)
    word 1: [13:0] xa, the sample before it, [29:16] xb, that first sample (signed 14 bit, after the polarity flip)

The server inserts a marker record when it could not keep up and tags were overwritten in the FPGA's ring of 8192:
word 0 = 0xFFFFFFFF (frame sample 127 never occurs), word 1 = the number of tags lost at that point. A marker with
0 lost is a keep-alive, sent every 0.5 s while there are no clicks.

Time of a click: the frame sample is on the FPGA's own 8 ns grid, the same index a raw capture of IN2 gives that
sample. crossing_time() interpolates the threshold crossing between xa and xb for a finer estimate.
"""
import argparse, json, socket, subprocess, sys, threading, time
import numpy as np

NTAGS = 8192                     # tags in the FPGA's ring
FRAME, NBINS = 125, 20
FRAME_WRAP = 1 << 25
TAG_DTYPE = np.dtype([("frame", "<u4"), ("sample", "u1"), ("xa", "<i2"), ("xb", "<i2")])
MARKER = 0xFFFF_FFFF
PORT = 5533


def _s14(v):
    v = (v & 0x3FFF).astype(np.int32)
    return np.where(v >= 8192, v - 16384, v).astype(np.int16)


def decode(words):
    """Tags from the stream's 32-bit words (word 0, word 1, word 0, ...), and the number of tags the markers in
    them report lost."""
    w = np.asarray(words, dtype=np.uint32).reshape(-1, 2)
    mark = w[:, 0] == MARKER
    lost = int(w[mark, 1].sum())
    w = w[~mark]
    t = np.zeros(len(w), TAG_DTYPE)
    t["frame"] = w[:, 0] >> 7
    t["sample"] = w[:, 0] & 0x7F
    t["xa"] = _s14(w[:, 1])
    t["xb"] = _s14(w[:, 1] >> 16)
    return t, lost


def unwrap_frames(frame, start=0):
    """Frame numbers as 64-bit integers that keep counting through the 25-bit wrap (tags are in time order)."""
    f = np.asarray(frame, dtype=np.int64)
    if len(f) == 0:
        return f
    d = np.diff(f, prepend=f[0])
    return f + FRAME_WRAP * np.cumsum(d < 0) + start


def crossing_time(tags, thr):
    """Frame sample of the threshold crossing, interpolated between the samples before and after it (in samples
    of 8 ns; the integer part is the tag's sample - 1). A click delayed by the hold-off (xa >= thr) gets its
    sample."""
    xa, xb = tags["xa"].astype(float), tags["xb"].astype(float)
    ok = (xa < thr) & (xb > xa)
    frac = np.where(ok, (xb - thr) / np.where(ok, xb - xa, 1.0), 0.0)
    return tags["sample"] - frac


def sample_histogram(tags):
    """Clicks per frame sample (125 values)."""
    return np.bincount(tags["sample"], minlength=FRAME)[:FRAME]


def bin_histogram(tags, start, gate=(0, 5)):
    """Clicks per output bin: bin j is frame samples start + 5 j + gate[0] .. start + 5 j + gate[1] - 1
    (circular). Returns (counts of the 20 bins, clicks outside every gate)."""
    rel = (tags["sample"].astype(int) - start) % FRAME
    j, k = rel // 5, rel % 5
    ok = (j < NBINS) & (k >= gate[0]) & (k < gate[1])
    return np.bincount(j[ok], minlength=NBINS)[:NBINS], int((~ok).sum())


def emulate(x, thr, rearm, holdoff=0, negative=False):
    """The tagger's decisions on a stream of IN2 samples, as rtl/h33_tag.v makes them (starting disarmed): a list of
    (index of the first sample at or above thr, xa, xb)."""
    out, armed, hold, prev = [], False, 0, 0
    for i, v in enumerate(np.asarray(x, dtype=np.int64)):
        v = int(min(8191, -v) if negative else v)
        if armed and v >= thr and hold == 0:
            out.append((i, prev, v))
            armed, hold = False, holdoff
        else:
            if v < rearm:
                armed = True
            if hold:
                hold -= 1
        prev = v
    return out


# ---------------------------------------------------------------------------------- server (on the Red Pitaya)
def _pump(rp, send, poll=1e-3):
    """Copy the tagger's settings and then every new tag to send(bytes) until the receiver goes away. Returns
    (tags sent, tags lost)."""
    sent = lost = 0
    last = time.time()
    try:
        send((json.dumps(rp.tagger_settings()) + "\n").encode())
        rp.skip_tags()                                       # start with the tags from now on
        while True:
            words, n_lost = rp.read_tag_words()
            if n_lost:
                lost += n_lost
                send(np.array([MARKER, n_lost], dtype="<u4").tobytes())
            if len(words):
                sent += len(words) // 2
                send(words.astype("<u4").tobytes())
                last = time.time()
            else:
                if time.time() - last > 0.5:                 # keep-alive: shows a receiver that has gone away
                    send(np.array([MARKER, 0], dtype="<u4").tobytes())
                    last = time.time()
                time.sleep(poll)
    except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
        pass
    return sent, lost


def serve(port=PORT, once=False):
    """TCP server: one client at a time."""
    import h33_pitaya as drv
    rp = drv.H33Pitaya()
    srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    srv.bind(("", port))
    srv.listen(1)
    print(f"h33 tag server on port {port}", flush=True)
    while True:
        conn, peer = srv.accept()
        conn.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        print(f"client {peer[0]}", flush=True)
        sent, lost = _pump(rp, conn.sendall)
        conn.close()
        print(f"client gone: {sent} tags sent, {lost} lost", flush=True)
        if once:
            break


def serve_stdout():
    """The same stream on standard output, for `ssh board python3 h33_tags.py serve --stdout`."""
    import h33_pitaya as drv
    rp = drv.H33Pitaya()
    out = sys.stdout.buffer

    def send(b):
        out.write(b)
        out.flush()
    sent, lost = _pump(rp, send)
    print(f"{sent} tags sent, {lost} lost", file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------------- receiver (workstation)
class Receiver:
    """Reads the tag stream in a background thread: from a TCP server (host, port), or with ssh=True from
    `ssh host "cd remote_dir && python3 h33_tags.py serve --stdout"`."""

    def __init__(self, host, port=PORT, ssh=False, remote_dir="/root/h33", timeout=10.0):
        self.proc = self.sock = None
        if ssh:
            cmd = ["ssh", "-o", "BatchMode=yes", host, f"cd {remote_dir} && exec python3 h33_tags.py serve --stdout"]
            self.proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stdin=subprocess.DEVNULL, bufsize=0)
            self._recv = lambda: self.proc.stdout.read(1 << 16)
        else:
            self.sock = socket.create_connection((host, port), timeout=timeout)
            self.sock.settimeout(None)
            self._recv = lambda: self.sock.recv(1 << 16)
        self.chunks, self.lock, self.closed = [], threading.Lock(), False
        self.thread = threading.Thread(target=self._reader, daemon=True)
        self.thread.start()
        line, t_end = b"", time.time() + timeout
        while b"\n" not in line:
            if time.time() > t_end or (self.closed and not self.chunks):
                self.close()
                raise ConnectionError("no header from the tag server (is the H33 image loaded, does ssh work "
                                      "without a prompt?)")
            time.sleep(0.01)
            line += self._take()
        line, rest = line.split(b"\n", 1)
        self.settings = json.loads(line)
        self.buf = rest

    def _reader(self):
        try:
            while True:
                c = self._recv()
                if not c:
                    break
                with self.lock:
                    self.chunks.append(c)
        except OSError:
            pass
        self.closed = True

    def _take(self):
        with self.lock:
            data, self.chunks = b"".join(self.chunks), []
        return data

    def read(self, seconds):
        """Tags received in the next `seconds` (and any received since the last call), and the number the server
        reported lost."""
        time.sleep(seconds)
        data = self.buf + self._take()
        n = len(data) // 8 * 8
        self.buf = data[n:]
        return decode(np.frombuffer(data[:n], dtype="<u4"))

    def close(self):
        if self.sock is not None:
            self.sock.close()
        if self.proc is not None:
            self.proc.kill()
            self.proc.wait()


def receive(host, port=PORT, seconds=5.0, start=None, out=None, ssh=False, remote_dir="/root/h33"):
    rx = Receiver(host, port, ssh=ssh, remote_dir=remote_dir)
    print("tagger:", rx.settings)
    rx.read(0)                                      # drop what arrived while the header was read
    tags, lost = rx.read(seconds)
    rx.close()
    print(f"{len(tags)} tags received, {lost} lost in the FPGA ring")
    if len(tags):
        fr = unwrap_frames(tags["frame"])
        span = int(fr[-1] - fr[0]) + 1
        print(f"frames {int(fr[0])} .. {int(fr[-1])} ({span * 1e-6:.3f} s): {len(tags) / span:.4f} clicks per frame, "
              f"{len(tags) / (span * 1e-6):.0f} per second")
        h = sample_histogram(tags)
        print("clicks per frame sample (0..124):")
        for k in range(0, FRAME, 25):
            print("  " + " ".join(f"{v:7d}" for v in h[k:k + 25]))
        if start is not None:
            hb, outside = bin_histogram(tags, start)
            print(f"clicks per bin (bin 0 at frame sample {start}): {hb.tolist()}, outside {outside}")
        if rx.settings.get("threshold") is not None:
            tc = crossing_time(tags, rx.settings["threshold"])
            print(f"pulse height at the first sample above threshold: {tags['xb'].min()} .. {tags['xb'].max()} codes; "
                  f"interpolated crossing within the sample: RMS {8 * (tc - np.round(tc.mean())).std():.2f} ns")
    if out:
        np.savez(out, tags=tags, lost=lost, settings=json.dumps(rx.settings))
        print(f"tags in {out}")
    return tags, lost


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("serve", help="stream the tags (run on the Red Pitaya)")
    a.add_argument("--port", type=int, default=PORT)
    a.add_argument("--once", action="store_true", help="exit when the first client leaves")
    a.add_argument("--stdout", action="store_true", help="write the stream to standard output (for ssh)")
    b = sub.add_parser("receive", help="receive and histogram the tags (run on the workstation)")
    b.add_argument("host", help="the board, or with --ssh its ssh destination (root@rp-xxxxxx.local)")
    b.add_argument("--ssh", action="store_true", help="run the server on the board through ssh and read its output")
    b.add_argument("--remote-dir", default="/root/h33", help="with --ssh: folder of h33_tags.py on the board")
    b.add_argument("--port", type=int, default=PORT)
    b.add_argument("--seconds", type=float, default=5.0)
    b.add_argument("--start", type=int, default=None, help="frame sample at which output bin 0 starts")
    b.add_argument("--out", default=None)
    args = ap.parse_args(argv)
    if args.cmd == "serve":
        serve_stdout() if args.stdout else serve(args.port, once=args.once)
    else:
        receive(args.host, args.port, args.seconds, args.start, args.out, ssh=args.ssh, remote_dir=args.remote_dir)


if __name__ == "__main__":
    main()

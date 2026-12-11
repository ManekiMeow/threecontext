// Click tagger for IN2 (an SNSPD's electrical pulses): threshold detection with re-arm level and hold-off, and a
// time tag per click in units of the core's own frames, written to a ring memory of 8192 tags.
//
//   xp = x, or -x with neg (so that the pulses compared are positive-going; -8192 -> 8191)
//   armed  : set by a sample xp < rearm, cleared by a click (and while disabled)
//   click  : en && armed && xp >= thr && no hold-off running. The `holdoff` samples after a click cannot click.
//   Two clicks are at least 2 samples apart (a click needs a sample below `rearm` after the previous one).
//
// A tag is four 32-bit words. Samples are signed 14 bit, after the polarity flip; xb is the first sample at or
// above the threshold, and the others are named by their place around it: xp xa [xb] xc xd xe.
//   word 0: [6:0]   frame sample of xb (the index the raw capture of IN2 gives that sample), [31:7] frame number
//                   (the low 25 bits of FRAME_CNT in that frame)
//   word 1: [13:0]  xa, the sample before xb, [29:16] xb. The crossing lies between them:
//                   t = sample - (xb - thr) / (xb - xa). xa >= thr marks a click that the hold-off delayed.
//   word 2: [13:0]  xc, the sample after xb, [29:16] xd, the sample after xc
//   word 3: [13:0]  xp, the sample before xa (the baseline in front of the pulse), [29:16] xe, the sample after xd
// xa..xd are what a fit of the pulse shape needs to time the click to a fraction of a sample (sw/h33_tags.py).
//
// The ring is 64 bits wide on the write side, two 32-bit halves of 16384 words: half 0 holds words 0 and 2, half 1
// words 1 and 3, both at address {slot, 0} (words 0, 1) and {slot, 1} (words 2, 3). A tag takes two write cycles,
// and two clicks are at least 2 samples apart, so the ring keeps up with every click.
// `count` is the number of complete tags written since the last `clr` (the newest is tag count - 1, in ring slot
// (count - 1) mod 8192). x, s and frame must belong to the same cycle. A tag whose click has been decided is
// written even if `en` drops meanwhile; `clr` drops it.
// Pipeline: 0 polarity, 1 decision, 2-3 waiting for xd and xe, 4 words 0 and 1 to the ring, 5 words 2 and 3.
`timescale 1ns / 1ps
module h33_tag (
  input  wire               clk,
  input  wire               rst,
  input  wire               en,
  input  wire               clr,        // one cycle: count = 0
  input  wire               neg,
  input  wire signed [13:0] thr,
  input  wire signed [13:0] rearm,
  input  wire [7:0]         holdoff,
  input  wire signed [13:0] x,
  input  wire [6:0]         s,
  input  wire [24:0]        frame,
  output reg                we,
  output reg  [13:0]        waddr,      // {slot, word >> 1}
  output reg  [63:0]        wdata,      // [31:0] to half 0 (word 0 or 2), [63:32] to half 1 (word 1 or 3)
  output reg  [31:0]        count
);
  // stage 0: polarity
  reg               en0;
  reg signed [13:0] x0;
  reg        [6:0]  s0;
  reg        [24:0] f0;
  // the samples before x0 (x1 is the one before x0), {frame, sample} of the last 3 samples, clicks of the last 3
  reg signed [13:0] x1, x2, x3, x4, x5;
  reg        [31:0] fs1, fs2, fs3;
  reg        [2:0]  cd;
  // stage 1: decision
  reg               armed;
  reg        [7:0]  hold_c;
  wire click = en0 && armed && (x0 >= thr) && (hold_c == 8'd0);
  // words 2 and 3 of the tag being written
  reg [63:0] w23;
  reg        ph;

  always @(posedge clk) begin
    if (rst) begin
      en0 <= 1'b0; x0 <= 14'sd0; s0 <= 7'd0; f0 <= 25'd0;
      x1 <= 14'sd0; x2 <= 14'sd0; x3 <= 14'sd0; x4 <= 14'sd0; x5 <= 14'sd0;
      fs1 <= 32'd0; fs2 <= 32'd0; fs3 <= 32'd0; cd <= 3'd0;
      armed <= 1'b0; hold_c <= 8'd0;
      w23 <= 64'd0; ph <= 1'b0;
      we <= 1'b0; waddr <= 14'd0; wdata <= 64'd0; count <= 32'd0;
    end else begin
      en0 <= en;
      x0  <= neg ? ((x == -14'sd8192) ? 14'sd8191 : -x) : x;
      s0  <= s;
      f0  <= frame;

      x1 <= x0; x2 <= x1; x3 <= x2; x4 <= x3; x5 <= x4;
      fs1 <= {f0, s0}; fs2 <= fs1; fs3 <= fs2;
      cd  <= {cd[1:0], click};

      if (!en0) begin
        armed <= 1'b0; hold_c <= 8'd0;
      end else if (click) begin
        armed <= 1'b0; hold_c <= holdoff;
      end else begin
        if (x0 < rearm) armed <= 1'b1;
        if (hold_c != 8'd0) hold_c <= hold_c - 8'd1;
      end

      we <= 1'b0;
      if (ph) begin                       // words 2 and 3; the tag is complete
        we <= 1'b1; waddr <= {count[12:0], 1'b1}; wdata <= w23; ph <= 1'b0; count <= count + 32'd1;
      end
      // 3 samples after the click: x0 = xe, x1 = xd, x2 = xc, x3 = xb, x4 = xa, x5 = xp, fs3 = xb's frame and
      // sample. The next click's cd[2] comes 2 or more cycles later, after ph (above) has been served.
      if (cd[2]) begin                    // words 0 and 1
        we    <= 1'b1;
        waddr <= {count[12:0], 1'b0};
        wdata <= {2'b00, x3, 2'b00, x4, fs3};
        w23   <= {2'b00, x0, 2'b00, x5, 2'b00, x1, 2'b00, x2};
        ph    <= 1'b1;
      end
      if (clr) begin
        count <= 32'd0; ph <= 1'b0; we <= 1'b0; cd <= 3'd0;
      end
    end
  end
endmodule

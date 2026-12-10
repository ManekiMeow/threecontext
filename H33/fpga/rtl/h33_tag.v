// Click tagger for IN2 (an SNSPD's electrical pulses): threshold detection with re-arm level and hold-off, and a
// time tag per click in units of the core's own frames, written to a ring memory of 8192 tags.
//
//   xp = x, or -x with neg (so that the pulses compared are positive-going; -8192 -> 8191)
//   armed  : set by a sample xp < rearm, cleared by a click (and while disabled)
//   click  : en && armed && xp >= thr && no hold-off running. The `holdoff` samples after a click cannot click.
//   Two clicks are at least 2 samples apart (a click needs a sample below `rearm` after the previous one).
//
// A tag is two 32-bit words, written to ring address {count[12:0], word}:
//   word 0: [6:0]   frame sample of the first sample at or above the threshold (the index the raw capture of
//                   IN2 gives that sample), [31:7] frame number (the low 25 bits of FRAME_CNT in that frame)
//   word 1: [13:0]  the sample before it (xp, signed 14 bit), [29:16] that first sample (xp). The crossing lies
//                   between them: t = sample - (xb - thr) / (xb - xa). xa >= thr marks a click that the hold-off
//                   delayed (the crossing was earlier).
// `count` is the number of complete tags written since the last `clr` (the newest is tag count - 1, in ring slot
// (count - 1) mod 8192). x, s and frame must belong to the same cycle.
// Pipeline: 0 polarity, 1 decision, 2 word 0 to the ring, 3 word 1 to the ring.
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
  output reg  [13:0]        waddr,
  output reg  [31:0]        wdata,
  output reg  [31:0]        count
);
  // stage 0: polarity
  reg               en0;
  reg signed [13:0] x0;
  reg        [6:0]  s0;
  reg        [24:0] f0;
  // stage 1: decision
  reg signed [13:0] x_prev;
  reg               armed;
  reg        [7:0]  hold_c;
  wire click = en0 && armed && (x0 >= thr) && (hold_c == 8'd0);
  // tag latch and the two ring writes
  reg [31:0] w0, w1;
  reg [1:0]  ph;

  always @(posedge clk) begin
    if (rst) begin
      en0 <= 1'b0; x0 <= 14'sd0; s0 <= 7'd0; f0 <= 25'd0;
      x_prev <= 14'sd0; armed <= 1'b0; hold_c <= 8'd0;
      w0 <= 32'd0; w1 <= 32'd0; ph <= 2'd0;
      we <= 1'b0; waddr <= 14'd0; wdata <= 32'd0; count <= 32'd0;
    end else begin
      en0 <= en;
      x0  <= neg ? ((x == -14'sd8192) ? 14'sd8191 : -x) : x;
      s0  <= s;
      f0  <= frame;

      x_prev <= x0;
      if (!en0) begin
        armed <= 1'b0; hold_c <= 8'd0;
      end else if (click) begin
        armed <= 1'b0; hold_c <= holdoff;
      end else begin
        if (x0 < rearm) armed <= 1'b1;
        if (hold_c != 8'd0) hold_c <= hold_c - 8'd1;
      end

      we <= 1'b0;
      if (ph == 2'd1) begin
        we <= 1'b1; waddr <= {count[12:0], 1'b0}; wdata <= w0; ph <= 2'd2;
      end else if (ph == 2'd2) begin
        we <= 1'b1; waddr <= {count[12:0], 1'b1}; wdata <= w1; ph <= 2'd0; count <= count + 32'd1;
      end
      if (click) begin                    // may coincide with ph == 2 of the previous tag: both proceed
        w0 <= {f0, s0};
        w1 <= {2'b00, x0, 2'b00, x_prev};
        ph <= 2'd1;
      end
      if (clr) begin
        count <= 32'd0; ph <= 2'd0; we <= 1'b0;
      end
    end
  end
endmodule

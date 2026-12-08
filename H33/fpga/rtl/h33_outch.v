// One output channel (OUT1 or OUT2).
//
// Compose engine (started by eng_start, ~108 cycles): for the 100 data samples k = 5*j + s of a window,
//   x_k = sat16( (amp_j * tpl[s]) >>> 15 )                       amplitude, +-32767 = full scale
//   v_k = lut_en ? sign(x_k) * LUT[ min(|x_k| >> 2, 8191) ]       arcsin predistortion, 14-bit DAC code
//               : x_k >>> 2
// writes them to a free bank of a triple buffer, and computes the compensation level
//   comp = sat14( -(sum_k v_k * recip(5 * n_comp)) >>> 20 ),  recip(n) = round(2^20 / n)
// so that the compensation samples cancel the window's data area (zero mean per frame).
//
// Playback (started by win_start, 125 samples): samples 0 .. 5*n_comp-1 play comp (if comp_en), samples up to 24 are
// dark (guard), samples 25..124 play the 100 data samples. At win_start the most recently finished bank is taken; if
// none has finished since the last window, the window is dark and late_pulse is raised. With three banks the engine
// never overwrites the bank being played or the one waiting, so any phase of win_start works.
// Then first-order pre-emphasis against the
// AC coupling of the modulator input:  u = v + (acc * pre_k) >>> 24,  acc += v - (acc >>> pre_leak).
`timescale 1ns / 1ps
module h33_outch (
  input  wire               clk,
  input  wire               rst,          // reset or hold: clears buffers, accumulators, output
  // compose engine
  input  wire               eng_start,
  input  wire [319:0]       amps,         // 20 amplitudes, signed 16 bit, stable while the engine runs
  input  wire [79:0]        tpl,          // pulse template, 5 x signed Q1.15
  input  wire               lut_en,
  input  wire               comp_en,
  input  wire [2:0]         n_comp,       // 0..5 compensation bins
  // LUT write port
  input  wire               lw_we,
  input  wire [12:0]        lw_addr,
  input  wire [12:0]        lw_data,
  // playback
  input  wire               win_start,
  input  wire               pre_en,
  input  wire signed [17:0] pre_k,
  input  wire [4:0]         pre_leak,
  input  wire               neg,
  output reg  signed [13:0] dac,
  output reg                clip_pulse,
  output reg                late_pulse,
  output wire               busy
);
  // ---------------------------------------------------------------- compose engine
  reg        e_act;
  reg [4:0]  e_j;
  reg [2:0]  e_s;
  reg [6:0]  e_k;
  reg  [1:0] front;                          // bank being played
  reg  [1:0] rbank;                          // finished bank waiting for the next window (valid if ready)
  reg  [1:0] wbank;                          // bank the engine writes
  assign busy = e_act;

  // stage 0: amplitude and template selected (registered for 125 MHz)
  reg               s0_v, s0_last;
  reg        [6:0]  s0_k;
  reg signed [15:0] s0_amp, s0_tpl;
  // stage 1: amplitude x template
  reg               s1_v, s1_last;
  reg        [6:0]  s1_k;
  reg signed [31:0] s1_p;
  // stage 2: saturate, LUT address
  reg               s2_v, s2_last, s2_neg;
  reg        [6:0]  s2_k;
  reg signed [15:0] s2_x;
  wire signed [16:0] s1_sh = s1_p >>> 15;
  wire signed [15:0] s1_x  = (s1_sh > 17'sd32767) ? 16'sd32767 : (s1_sh < -17'sd32768) ? -16'sd32768 : s1_sh[15:0];
  wire        [15:0] s1_mag = s1_x[15] ? (~s1_x + 16'd1) : s1_x;      // |x|, 0..32768
  wire        [12:0] s1_idx = (s1_mag[15:2] > 14'd8191) ? 13'd8191 : s1_mag[14:2];
  wire        [12:0] lut_q;
  // stage 2b: LUT output registered (for 125 MHz)
  reg               t_v, t_last, t_neg;
  reg        [6:0]  t_k;
  reg signed [15:0] t_x;
  reg        [12:0] t_lut;
  // stage 3: data sample, buffer write, running sum
  reg               s3_v, s3_last;
  reg        [6:0]  s3_k;
  reg signed [13:0] s3_v14;
  reg signed [20:0] sum;
  // comp
  reg               c1_v, c2_v;
  reg signed [20:0] c1_sum;
  reg signed [40:0] c2_p;
  reg signed [13:0] comp_back, comp_front;
  reg               ready, fvalid;

  wire signed [13:0] lut_s = t_neg ? -$signed({1'b0, t_lut}) : $signed({1'b0, t_lut});
  wire signed [13:0] lin_s = t_x >>> 2;
  wire signed [13:0] v_new = lut_en ? lut_s : lin_s;

  reg [18:0] recip;
  always @(*) begin
    case (n_comp)
      3'd1: recip = 19'd209715;   // 2^20 / 5
      3'd2: recip = 19'd104858;   // 2^20 / 10
      3'd3: recip = 19'd69905;    // 2^20 / 15
      3'd4: recip = 19'd52429;    // 2^20 / 20
      3'd5: recip = 19'd41943;    // 2^20 / 25
      default: recip = 19'd0;
    endcase
  end
  wire signed [40:0] c_neg = -(c2_p >>> 20);

  h33_sdpram #(.DW(13), .AW(13)) lut (
    .clk(clk), .we(lw_we), .waddr(lw_addr), .wdata(lw_data), .raddr(s1_idx), .rdata(lut_q));

  wire [13:0] buf_q;
  wire [8:0]  buf_raddr;
  h33_sdpram #(.DW(14), .AW(9)) wbuf (
    .clk(clk), .we(s3_v), .waddr({wbank, s3_k}), .wdata(s3_v14), .raddr(buf_raddr), .rdata(buf_q));
  // free bank for the engine: not the one playing, not the one waiting
  wire [1:0] busy_b = ready ? rbank : front;
  wire [1:0] free_b = (front != 2'd0 && busy_b != 2'd0) ? 2'd0 :
                      (front != 2'd1 && busy_b != 2'd1) ? 2'd1 : 2'd2;

  always @(posedge clk) begin
    if (rst) begin
      e_act <= 1'b0; e_j <= 5'd0; e_s <= 3'd0; e_k <= 7'd0;
      s0_v <= 1'b0; s0_last <= 1'b0; s0_k <= 7'd0; s0_amp <= 16'sd0; s0_tpl <= 16'sd0;
      t_v <= 1'b0; t_last <= 1'b0; t_neg <= 1'b0; t_k <= 7'd0; t_x <= 16'sd0; t_lut <= 13'd0;
      s1_v <= 1'b0; s1_last <= 1'b0; s1_k <= 7'd0; s1_p <= 32'sd0;
      s2_v <= 1'b0; s2_last <= 1'b0; s2_neg <= 1'b0; s2_k <= 7'd0; s2_x <= 16'sd0;
      s3_v <= 1'b0; s3_last <= 1'b0; s3_k <= 7'd0; s3_v14 <= 14'sd0; sum <= 21'sd0;
      c1_v <= 1'b0; c2_v <= 1'b0; c1_sum <= 21'sd0; c2_p <= 41'sd0;
      comp_back <= 14'sd0; ready <= 1'b0; rbank <= 2'd1; wbank <= 2'd1;
    end else begin
      // counters
      if (eng_start) begin
        e_act <= 1'b1; e_j <= 5'd0; e_s <= 3'd0; e_k <= 7'd0; wbank <= free_b;
      end else if (e_act) begin
        if (e_k == 7'd99) e_act <= 1'b0;
        e_k <= e_k + 7'd1;
        if (e_s == 3'd4) begin e_s <= 3'd0; e_j <= e_j + 5'd1; end
        else e_s <= e_s + 3'd1;
      end
      // stage 0
      s0_v    <= e_act;
      s0_last <= e_act && e_k == 7'd99;
      s0_k    <= e_k;
      s0_amp  <= amps[16*e_j +: 16];
      s0_tpl  <= tpl[16*e_s +: 16];
      // stage 1
      s1_v    <= s0_v;
      s1_last <= s0_last;
      s1_k    <= s0_k;
      s1_p    <= s0_amp * s0_tpl;
      // stage 2 (LUT read in flight)
      s2_v    <= s1_v;
      s2_last <= s1_last;
      s2_k    <= s1_k;
      s2_x    <= s1_x;
      s2_neg  <= s1_x[15];
      // stage 2b
      t_v     <= s2_v;
      t_last  <= s2_last;
      t_k     <= s2_k;
      t_x     <= s2_x;
      t_neg   <= s2_neg;
      t_lut   <= lut_q;
      // stage 3
      s3_v    <= t_v;
      s3_last <= t_last;
      s3_k    <= t_k;
      s3_v14  <= v_new;
      if (t_v) sum <= (t_k == 7'd0) ? $signed({{7{v_new[13]}}, v_new}) : sum + $signed({{7{v_new[13]}}, v_new});
      // compensation
      c1_v   <= s3_last;
      c1_sum <= sum;
      c2_v   <= c1_v;
      c2_p   <= c1_sum * $signed({1'b0, recip});
      if (c2_v) begin
        comp_back <= (c_neg > 41'sd8191) ? 14'sd8191 : (c_neg < -41'sd8192) ? -14'sd8192 : c_neg[13:0];
        ready     <= 1'b1;
        rbank     <= wbank;
      end else if (win_start && ready) begin
        ready <= 1'b0;
      end
    end
  end

  // ---------------------------------------------------------------- playback
  reg        w_act;
  reg [6:0]  w;
  reg [1:0]  q1_sel;                       // 0 dark, 1 comp, 2 data
  reg signed [13:0] q2_v;
  reg signed [31:0] acc;
  reg signed [49:0] m;
  reg signed [13:0] q3_v;
  wire [6:0] wd = w - 7'd25;
  assign buf_raddr = {front, wd};
  wire [6:0] n5 = {4'd0, n_comp} * 7'd5;
  // m >>> 24 lies in [-2^25, 2^25), so 27 bits hold the sum exactly ($signed: a concatenation is unsigned)
  wire signed [26:0] u_full = $signed({{13{q3_v[13]}}, q3_v}) + $signed({m[49], m[49:24]});
  wire signed [13:0] u = (u_full > 27'sd8191) ? 14'sd8191 : (u_full < -27'sd8192) ? -14'sd8192 : u_full[13:0];
  wire               u_clip = (u_full > 27'sd8191) || (u_full < -27'sd8192);

  always @(posedge clk) begin
    if (rst) begin
      w_act <= 1'b0; w <= 7'd0; front <= 2'd0; fvalid <= 1'b0; comp_front <= 14'sd0;
      q1_sel <= 2'd0; q2_v <= 14'sd0; acc <= 32'sd0; m <= 50'sd0; q3_v <= 14'sd0;
      dac <= 14'sd0; clip_pulse <= 1'b0; late_pulse <= 1'b0;
    end else begin
      late_pulse <= 1'b0;
      if (win_start) begin
        w_act <= 1'b1; w <= 7'd0;
        if (ready) begin
          front <= rbank; comp_front <= comp_back; fvalid <= 1'b1;
        end else begin
          fvalid <= 1'b0; late_pulse <= 1'b1;
        end
      end else if (w_act) begin
        w <= (w == 7'd124) ? 7'd0 : w + 7'd1;
      end
      // q1: select (the buffer address is combinational from w and front; the RAM output lines up with q2).
      // On a win_start cycle w, front and fvalid still belong to the old window, whose last sample (w = 124,
      // data k = 99) is selected here like any other; the new window's state applies from the next cycle.
      if (!w_act)                       q1_sel <= 2'd0;
      else if (!fvalid)                 q1_sel <= 2'd0;
      else if (w >= 7'd25)              q1_sel <= 2'd2;
      else if (comp_en && w < n5)       q1_sel <= 2'd1;
      else                              q1_sel <= 2'd0;
      // q2: sample value
      q2_v <= (q1_sel == 2'd2) ? $signed(buf_q) : (q1_sel == 2'd1) ? comp_front : 14'sd0;
      // q3: pre-emphasis accumulator and product
      if (pre_en) acc <= acc + $signed({{18{q2_v[13]}}, q2_v}) - (acc >>> pre_leak);
      else        acc <= 32'sd0;
      m    <= acc * pre_k;
      q3_v <= q2_v;
      // q4: output
      // sign flip by inverting every bit (-u - 1): this mirrors the DAC's offset-binary code exactly about mid-scale
      // (the DAC's zero lies half an LSB below code 0) and needs no carry chain after the adder (125 MHz timing)
      dac        <= neg ? ~u : u;
      clip_pulse <= u_clip;
    end
  end
endmodule

// H33 experiment core: everything in the 125 MHz ADC clock domain. Technology independent (no Xilinx primitives).
//
// Frame: 125 samples (1 us); bins of 5 samples (40 ns). See H33/fpga-design.md and H33/fpga/README.md.
//   OUT1 plays the prep vector (or the triangle scan) in a 125-sample window starting at frame sample out1_off:
//        samples 0..5*n_comp-1 compensation, up to 24 dark, 25..124 the 20 data bins.
//   IN1  has IN_OFF subtracted (and is negated with adc_neg), then is integrated in 20 bins starting at frame
//        sample in_delay -> a (18 bit) -> y = U a (16 bit).
//   OUT2 plays y (or the triangle scan, or nothing in acquire mode) in a window starting at frame sample out2_off.
//   IN2  is the click input (an SNSPD): each threshold crossing is time-tagged with its frame number, frame
//        sample and the six samples around it, and written to a ring of 8192 tags (h33_tag.v), for a workstation
//        to read out and process.
//   DIO0_P (sync_o) is high for sync_width samples starting at frame sample sync_off (not needed with the tagger).
//   Hold (DIO1_P high, or the soft hold bit): OUT1 = OUT2 = 0, sync low, frame counter stopped at 0, all
//   datapath state cleared. On release a new frame 0 starts. The soft hold bit is set at reset.
//
// Register bus (byte addresses, 32-bit words): see the map in H33/fpga/README.md. req is a one-cycle pulse;
// ack follows 2 (write) or 3 (read) cycles later.
`timescale 1ns / 1ps
module h33_core (
  input  wire               clk,
  input  wire               rst,
  input  wire signed [13:0] adc_in,      // IN1, two's complement
  input  wire signed [13:0] adc_in2,     // IN2, two's complement (raw capture only, for tests)
  input  wire               hold_pin,    // DIO1_P, asynchronous
  input  wire               pll_locked,
  output reg  signed [13:0] dac1,        // OUT1, two's complement
  output reg  signed [13:0] dac2,        // OUT2
  output reg                sync_o,      // DIO0_P
  output wire               hold_o,
  output wire               frame_o,     // toggles every frame (LED heartbeat)
  // register bus
  input  wire               bus_req,
  input  wire               bus_we,
  input  wire [19:0]        bus_addr,
  input  wire [31:0]        bus_wdata,
  output reg  [31:0]        bus_rdata,
  output reg                bus_ack
);
  localparam [31:0] ID = 32'h4833_0004;   // "H3" 0x0004: IN2 click tags of 4 words (0x0003: of 2 words)

  // ------------------------------------------------------------------ registers
  reg        soft_hold;
  reg [1:0]  mode;            // 0 run, 1 bypass, 2 acquire
  reg        tri_en1, tri_en2, comp1_en, comp2_en, pre1_en, pre2_en, lut1_en, lut2_en, adc_neg, dac1_neg, dac2_neg;
  reg        raw_in2;         // raw capture source: 0 IN1 (after adc_neg, as integrated), 1 IN2 (as received)
  reg [6:0]  sync_off, sync_w, in_delay, out1_off, out2_off;
  reg signed [13:0] in_off;   // IN1 offset (ADC codes), subtracted before adc_neg and the bins
  reg        tag_en, tag_neg, tag_clr;       // IN2 click tagger
  reg [7:0]  tag_holdoff;
  reg signed [13:0] tag_thr, tag_rearm;
  reg [15:0] tpl_out [0:4];
  reg [15:0] tpl_in  [0:4];
  reg [2:0]  ncomp1, ncomp2;
  reg [4:0]  a_shift;
  reg [5:0]  y_shift;
  reg [1:0]  ctx_slot, prep_slot;
  reg [15:0] tri_step, tri_amp;
  reg [17:0] pre_k1, pre_k2;
  reg [4:0]  pre_leak;
  reg [3:0]  raw_frames_m1;
  reg        ring_freeze;
  reg [15:0] prep [0:79];      // 4 slots x 20 amplitudes

  // counters / status
  reg [31:0] hold_cnt, frame_cnt, clip1_cnt, clip2_cnt, late1_cnt, late2_cnt, ring_cnt, cap_cnt;

  // ------------------------------------------------------------------ hold, frame counter, sync
  reg  [2:0] hold_sync;
  always @(posedge clk) hold_sync <= {hold_sync[1:0], hold_pin};
  wire hold_s = hold_sync[2];
  reg  hold_s_d;
  wire hold   = hold_s | soft_hold;
  wire run    = ~hold;
  wire dp_rst = rst | hold;
  assign hold_o = hold;

  reg  [6:0] fcnt;
  reg        frame_t;
  assign frame_o = frame_t;
  wire frame_start = run && fcnt == 7'd0;
  always @(posedge clk) begin
    if (rst) begin
      fcnt <= 7'd0; frame_t <= 1'b0; sync_o <= 1'b0; hold_s_d <= 1'b0;
    end else begin
      hold_s_d <= hold_s;
      fcnt     <= hold ? 7'd0 : (fcnt == 7'd124) ? 7'd0 : fcnt + 7'd1;
      if (frame_start) frame_t <= ~frame_t;
      sync_o   <= run && (((fcnt >= sync_off) ? fcnt - sync_off : fcnt + 7'd125 - sync_off) < sync_w);
    end
  end

  // ------------------------------------------------------------------ triangle scan (one level per frame)
  reg signed [16:0] tri_l;
  reg               tri_up;
  wire signed [16:0] tri_hi = $signed({1'b0, tri_amp});
  wire signed [16:0] tri_st = $signed({1'b0, tri_step});
  always @(posedge clk) begin
    if (rst) begin
      tri_l <= 17'sd0; tri_up <= 1'b1;
    end else if (frame_start) begin
      if (tri_up) begin
        if (tri_l + tri_st >= tri_hi) begin tri_l <= tri_hi; tri_up <= 1'b0; end
        else tri_l <= tri_l + tri_st;
      end else begin
        if (tri_l - tri_st <= -tri_hi) begin tri_l <= -tri_hi; tri_up <= 1'b1; end
        else tri_l <= tri_l - tri_st;
      end
    end
  end
  wire [15:0] tri_p = tri_l[15:0];
  wire [15:0] tri_n = -tri_l[15:0];

  // amplitude vectors
  wire [319:0] y;
  wire [319:0] tri_vec, prep_vec;
  genvar g;
  generate
    for (g = 0; g < 20; g = g + 1) begin : amp
      assign tri_vec [16*g +: 16] = (g % 2) ? tri_n : tri_p;
      assign prep_vec[16*g +: 16] = prep[prep_slot*20 + g];
    end
  endgenerate
  // the selected prep vector is registered, so that the slot multiplexer is not in front of OUT1's template
  // multiplier (timing). It changes only by software. The triangle level is not delayed: it changes at a frame
  // start and bin 0 uses it at once.
  reg  [319:0] prep_vec_r;
  always @(posedge clk) prep_vec_r <= prep_vec;
  wire [319:0] amps1 = tri_en1 ? tri_vec : prep_vec_r;
  wire [319:0] amps2 = tri_en2 ? tri_vec : (mode == 2'd2) ? 320'd0 : y;

  // ------------------------------------------------------------------ input, matrix multiply
  // x = sat14(+-(adc_in - in_off)); with in_off = 0 this is adc_in, or -adc_in with -8192 -> 8191
  wire signed [14:0] x_d = adc_neg ? ({in_off[13], in_off} - {adc_in[13], adc_in})
                                   : ({adc_in[13], adc_in} - {in_off[13], in_off});
  wire signed [13:0] x   = (x_d >  15'sd8191) ?  14'sd8191 :
                           (x_d < -15'sd8192) ? -14'sd8192 : x_d[13:0];
  reg  signed [13:0] x_r, x2_r;
  always @(posedge clk) begin x_r <= x; x2_r <= adc_in2; end

  // Ring buffer bookkeeping. The freeze acts on whole captures: a capture that starts while the freeze bit is clear
  // gets the next ring number and writes all of its a and y, even if the freeze is set meanwhile; one that starts
  // while it is set writes nothing and takes no number. So every slot holds a complete capture, and RING_CNT (the
  // ring number + 1 of the newest complete capture) is still right after any sequence of freezes.
  wire cap_start = run && fcnt == in_delay;
  reg  [1:0]  ctx_lat;
  reg  [5:0]  cap_slot;
  reg         cap_wen;       // the current capture is written to the ring
  reg  [31:0] cap_num;       // its ring number
  reg  [31:0] ring_wp;       // ring numbers handed out so far
  always @(posedge clk) begin
    if (rst) begin
      ctx_lat <= 2'd0; cap_slot <= 6'd0; cap_cnt <= 32'd0; cap_wen <= 1'b0; cap_num <= 32'd0; ring_wp <= 32'd0;
    end else if (cap_start) begin
      ctx_lat <= ctx_slot; cap_cnt <= cap_cnt + 32'd1; cap_wen <= !ring_freeze;
      if (!ring_freeze) begin cap_slot <= ring_wp[5:0]; cap_num <= ring_wp; ring_wp <= ring_wp + 32'd1; end
    end
  end

  wire               a_valid;
  wire [4:0]         a_idx;
  wire signed [17:0] a;
  h33_in u_in (
    .clk(clk), .rst(dp_rst), .start(cap_start), .x(x_r),
    .tpl({tpl_in[4], tpl_in[3], tpl_in[2], tpl_in[1], tpl_in[0]}), .a_shift(a_shift),
    .a_valid(a_valid), .a_idx(a_idx), .a(a));

  wire        y_valid;
  reg         st1, st1_we, st2;
  (* max_fanout = 40 *) reg  [19:0] b_addr;     // high fanout: let synthesis replicate them
  (* max_fanout = 40 *) reg  [31:0] b_wdata;
  wire        wr = st1 && st1_we;
  wire [3:0]  region = b_addr[19:16];
  h33_mac u_mac (
    .clk(clk), .rst(dp_rst), .a_valid(a_valid), .a_idx(a_idx), .a(a), .slot(ctx_lat),
    .bypass(mode == 2'd1), .y_shift(y_shift),
    .cw_we(wr && region == 4'h1), .cw_slot(b_addr[13:12]), .cw_row(b_addr[11:7]), .cw_col(b_addr[6:2]),
    .cw_data(b_wdata[17:0]),
    .y_valid(y_valid), .y(y));

  // ------------------------------------------------------------------ output channels
  wire win1 = run && fcnt == out1_off;
  wire win2 = run && fcnt == out2_off;
  wire signed [13:0] o1, o2;
  wire clip1, clip2, late1, late2, busy1, busy2;
  h33_outch u_out1 (
    .clk(clk), .rst(dp_rst), .eng_start(win1), .amps(amps1),
    .tpl({tpl_out[4], tpl_out[3], tpl_out[2], tpl_out[1], tpl_out[0]}),
    .lut_en(lut1_en), .comp_en(comp1_en), .n_comp(ncomp1),
    .lw_we(wr && region == 4'h3), .lw_addr(b_addr[14:2]), .lw_data(b_wdata[12:0]),
    .win_start(win1), .pre_en(pre1_en), .pre_k(pre_k1), .pre_leak(pre_leak), .neg(dac1_neg),
    .dac(o1), .clip_pulse(clip1), .late_pulse(late1), .busy(busy1));
  h33_outch u_out2 (
    .clk(clk), .rst(dp_rst), .eng_start(y_valid), .amps(amps2),
    .tpl({tpl_out[4], tpl_out[3], tpl_out[2], tpl_out[1], tpl_out[0]}),
    .lut_en(lut2_en), .comp_en(comp2_en), .n_comp(ncomp2),
    .lw_we(wr && region == 4'h4), .lw_addr(b_addr[14:2]), .lw_data(b_wdata[12:0]),
    .win_start(win2), .pre_en(pre2_en), .pre_k(pre_k2), .pre_leak(pre_leak), .neg(dac2_neg),
    .dac(o2), .clip_pulse(clip2), .late_pulse(late2), .busy(busy2));

  always @(posedge clk) begin
    dac1 <= hold ? 14'sd0 : o1;
    dac2 <= hold ? 14'sd0 : o2;
  end

  // ------------------------------------------------------------------ ring buffer of a and y (64 frames)
  reg  [4:0] yw;
  reg        yw_act;
  reg  [5:0] y_slot;
  reg        y_wen;          // y_valid comes ~107 cycles after cap_start, before the next one: cap_* still apply
  reg [31:0] y_num;
  wire [15:0] y_word = y[16*yw +: 16];
  always @(posedge clk) begin
    if (dp_rst) begin
      yw <= 5'd0; yw_act <= 1'b0; y_slot <= 6'd0; y_wen <= 1'b0; y_num <= 32'd0;
    end else if (y_valid) begin
      yw <= 5'd0; yw_act <= 1'b1; y_slot <= cap_slot; y_wen <= cap_wen; y_num <= cap_num;
    end else if (yw_act) begin
      if (yw == 5'd19) yw_act <= 1'b0;
      yw <= yw + 5'd1;
    end
  end
  always @(posedge clk) begin
    if (rst) ring_cnt <= 32'd0;
    else if (yw_act && yw == 5'd19 && y_wen) ring_cnt <= y_num + 32'd1;
  end
  wire [17:0] ring_a_q;
  wire [15:0] ring_y_q;
  h33_sdpram #(.DW(18), .AW(11)) u_ring_a (
    .clk(clk), .we(a_valid && cap_wen), .waddr({cap_slot, a_idx}), .wdata(a),
    .raddr(b_addr[12:2]), .rdata(ring_a_q));
  h33_sdpram #(.DW(16), .AW(11)) u_ring_y (
    .clk(clk), .we(yw_act && y_wen), .waddr({y_slot, yw}), .wdata(y_word),
    .raddr(b_addr[12:2]), .rdata(ring_y_q));

  // ------------------------------------------------------------------ raw ADC capture (up to 16 frames)
  reg        raw_arm, raw_busy, raw_done;
  reg  [3:0] raw_f;
  wire       raw_go = raw_arm && !raw_busy && frame_start;    // sample 0 of frame 0 is written in this cycle
  wire       raw_we = (raw_busy && run) || raw_go;
  always @(posedge clk) begin
    if (rst) begin
      raw_busy <= 1'b0; raw_done <= 1'b0; raw_f <= 4'd0;
    end else begin
      if (raw_go) begin
        raw_busy <= 1'b1; raw_done <= 1'b0; raw_f <= 4'd0;
      end else begin
        // armed: the previous capture's done flag goes at once, not when the new capture starts (held, that is
        // never, and a driver polling for done would read the old data)
        if (raw_arm) raw_done <= 1'b0;
        if (raw_busy && run && fcnt == 7'd124) begin
          if (raw_f == raw_frames_m1) begin raw_busy <= 1'b0; raw_done <= 1'b1; end
          raw_f <= raw_f + 4'd1;
        end
      end
    end
  end
  wire [13:0] raw_q;
  h33_sdpram #(.DW(14), .AW(11)) u_raw (
    .clk(clk), .we(raw_we), .waddr({raw_go ? 4'd0 : raw_f, fcnt}), .wdata(raw_in2 ? x2_r : x_r), .raddr(b_addr[12:2]),
    .rdata(raw_q));

  // ------------------------------------------------------------------ click tagger on IN2
  // tg_x at tg_s is raw-capture sample tg_s of IN2; one cycle after fcnt, frame_cnt is that frame's number for
  // every sample of the frame, sample 0 included
  reg  signed [13:0] tg_x;
  reg         [6:0]  tg_s;
  reg                tg_run;
  always @(posedge clk) begin tg_x <= x2_r; tg_s <= fcnt; tg_run <= run; end
  wire        tg_we;
  wire [13:0] tg_waddr;
  wire [63:0] tg_wdata;
  wire [31:0] tag_cnt, tag_q0, tag_q1;
  h33_tag u_tag (
    .clk(clk), .rst(rst), .en(tag_en && tg_run), .clr(tag_clr), .neg(tag_neg), .thr(tag_thr), .rearm(tag_rearm),
    .holdoff(tag_holdoff), .x(tg_x), .s(tg_s), .frame(frame_cnt[24:0]),
    .we(tg_we), .waddr(tg_waddr), .wdata(tg_wdata), .count(tag_cnt));
  // The ring spans regions 7 and 8 (0x70000-0x8FFFF): tag n's word w is at 0x70000 + n<<4 + w<<2, so for
  // b_addr in those regions, n = {b_addr[19], b_addr[15:4]} and w = b_addr[3:2]. Half 0 holds words 0 and 2,
  // half 1 words 1 and 3 (h33_tag.v), at {n, w[1]}.
  wire [13:0] tag_raddr = {b_addr[19], b_addr[15:3]};
  h33_sdpram #(.DW(32), .AW(14)) u_tags0 (
    .clk(clk), .we(tg_we), .waddr(tg_waddr), .wdata(tg_wdata[31:0]), .raddr(tag_raddr), .rdata(tag_q0));
  h33_sdpram #(.DW(32), .AW(14)) u_tags1 (
    .clk(clk), .we(tg_we), .waddr(tg_waddr), .wdata(tg_wdata[63:32]), .raddr(tag_raddr), .rdata(tag_q1));

  // ------------------------------------------------------------------ status counters
  always @(posedge clk) begin
    if (rst) begin
      hold_cnt <= 32'd0; frame_cnt <= 32'd0;
    end else begin
      if (hold_s && !hold_s_d) hold_cnt <= hold_cnt + 32'd1;
      if (frame_start) frame_cnt <= frame_cnt + 32'd1;
    end
  end
  reg cnt_clr;
  always @(posedge clk) begin
    if (rst || cnt_clr) begin
      clip1_cnt <= 32'd0; clip2_cnt <= 32'd0; late1_cnt <= 32'd0; late2_cnt <= 32'd0;
    end else begin
      if (clip1) clip1_cnt <= clip1_cnt + 32'd1;
      if (clip2) clip2_cnt <= clip2_cnt + 32'd1;
      if (late1) late1_cnt <= late1_cnt + 32'd1;
      if (late2) late2_cnt <= late2_cnt + 32'd1;
    end
  end

  // ------------------------------------------------------------------ register bus
  integer k;
  initial for (k = 0; k < 80; k = k + 1) prep[k] = 16'd0;

  always @(posedge clk) begin
    if (rst) begin
      st1 <= 1'b0; st1_we <= 1'b0; st2 <= 1'b0; bus_ack <= 1'b0; bus_rdata <= 32'd0;
      b_addr <= 20'd0; b_wdata <= 32'd0;
      soft_hold <= 1'b1; mode <= 2'd0;
      {tri_en1, tri_en2, comp1_en, comp2_en, pre1_en, pre2_en, lut1_en, lut2_en, adc_neg, dac1_neg, dac2_neg,
       raw_in2} <= 12'd0;
      sync_off <= 7'd25; sync_w <= 7'd8; in_delay <= 7'd25; out1_off <= 7'd0; out2_off <= 7'd0; in_off <= 14'sd0;
      for (k = 0; k < 5; k = k + 1) begin
        tpl_out[k] <= (k < 4) ? 16'h7fff : 16'h0000;
        tpl_in[k]  <= (k < 4) ? 16'h4000 : 16'h0000;
      end
      ncomp1 <= 3'd4; ncomp2 <= 3'd4; a_shift <= 5'd12; y_shift <= 6'd17;
      ctx_slot <= 2'd0; prep_slot <= 2'd0; tri_step <= 16'd64; tri_amp <= 16'd32767;
      pre_k1 <= 18'd42196; pre_k2 <= 18'd42196; pre_leak <= 5'd16;
      raw_frames_m1 <= 4'd0; ring_freeze <= 1'b0; raw_arm <= 1'b0; cnt_clr <= 1'b0;
      tag_en <= 1'b0; tag_neg <= 1'b0; tag_clr <= 1'b0; tag_holdoff <= 8'd0;
      tag_thr <= 14'sd1000; tag_rearm <= 14'sd500;
    end else begin
      cnt_clr <= 1'b0;
      tag_clr <= 1'b0;
      if (raw_busy) raw_arm <= 1'b0;
      // stage 0: latch the request
      st1    <= bus_req;
      st1_we <= bus_we;
      // no clock enable: bus_addr and bus_wdata change only together with bus_req and then stay until the next
      // request, so a plain delay holds the same values through the access (and bus_req has 52 x replicas less load)
      b_addr <= bus_addr; b_wdata <= bus_wdata;
      // stage 1: writes (RAM write enables are decoded from st1 above); reads present their address
      st2     <= st1 && !st1_we;
      if (wr && region == 4'h0) begin
        case (b_addr[7:2])
          6'h01: {raw_in2, dac2_neg, dac1_neg, adc_neg, lut2_en, lut1_en, pre2_en, pre1_en, comp2_en, comp1_en,
                  tri_en2, tri_en1, mode, soft_hold} <= b_wdata[14:0];
          6'h08: begin sync_off <= b_wdata[6:0]; sync_w <= b_wdata[14:8]; end
          6'h09: in_delay <= b_wdata[6:0];
          6'h0A: begin out1_off <= b_wdata[6:0]; out2_off <= b_wdata[14:8]; end
          6'h0C, 6'h0D, 6'h0E, 6'h0F, 6'h10: tpl_out[b_addr[7:2] - 6'h0C] <= b_wdata[15:0];
          6'h11, 6'h12, 6'h13, 6'h14, 6'h15: tpl_in[b_addr[7:2] - 6'h11] <= b_wdata[15:0];
          6'h16: begin ncomp1 <= b_wdata[2:0]; ncomp2 <= b_wdata[10:8]; end
          6'h17: begin a_shift <= b_wdata[4:0]; y_shift <= b_wdata[13:8]; end
          6'h19: begin ctx_slot <= b_wdata[1:0]; prep_slot <= b_wdata[9:8]; end
          6'h1B: tri_step <= b_wdata[15:0];
          6'h1C: tri_amp  <= b_wdata[15:0];
          6'h1D: pre_k1   <= b_wdata[17:0];
          6'h1E: pre_k2   <= b_wdata[17:0];
          6'h1F: pre_leak <= b_wdata[4:0];
          6'h20: begin raw_arm <= b_wdata[0]; ring_freeze <= b_wdata[1]; raw_frames_m1 <= b_wdata[11:8]; end
          6'h22: cnt_clr <= b_wdata[0];
          6'h24: in_off  <= b_wdata[13:0];
          6'h25: begin tag_en <= b_wdata[0]; tag_neg <= b_wdata[1]; tag_clr <= b_wdata[2];
                       tag_holdoff <= b_wdata[15:8]; end
          6'h26: begin tag_thr <= b_wdata[13:0]; tag_rearm <= b_wdata[29:16]; end
          default: ;
        endcase
      end
      if (wr && region == 4'h2 && b_addr[6:2] < 5'd20)
        prep[b_addr[8:7]*20 + b_addr[6:2]] <= b_wdata[15:0];
      // stage 2: read data (RAM outputs are valid now)
      bus_ack <= (st1 && st1_we) || st2;
      if (st2) begin
        case (region)
          4'h0: case (b_addr[7:2])
                  6'h00: bus_rdata <= ID;
                  6'h01: bus_rdata <= {17'd0, raw_in2, dac2_neg, dac1_neg, adc_neg, lut2_en, lut1_en, pre2_en, pre1_en,
                                       comp2_en, comp1_en, tri_en2, tri_en1, mode, soft_hold};
                  6'h02: bus_rdata <= {28'd0, busy2, pll_locked, hold, hold_s};
                  6'h03: bus_rdata <= hold_cnt;
                  6'h04: bus_rdata <= frame_cnt;
                  6'h05: bus_rdata <= clip1_cnt;
                  6'h06: bus_rdata <= clip2_cnt;
                  6'h07: bus_rdata <= late1_cnt;
                  6'h08: bus_rdata <= {17'd0, sync_w, 1'b0, sync_off};
                  6'h09: bus_rdata <= {25'd0, in_delay};
                  6'h0A: bus_rdata <= {17'd0, out2_off, 1'b0, out1_off};
                  6'h0B: bus_rdata <= late2_cnt;
                  6'h0C, 6'h0D, 6'h0E, 6'h0F, 6'h10: bus_rdata <= {16'd0, tpl_out[b_addr[7:2] - 6'h0C]};
                  6'h11, 6'h12, 6'h13, 6'h14, 6'h15: bus_rdata <= {16'd0, tpl_in[b_addr[7:2] - 6'h11]};
                  6'h16: bus_rdata <= {21'd0, ncomp2, 5'd0, ncomp1};
                  6'h17: bus_rdata <= {18'd0, y_shift, 3'd0, a_shift};
                  6'h18: bus_rdata <= {15'd0, tri_l};
                  6'h19: bus_rdata <= {22'd0, prep_slot, 6'd0, ctx_slot};
                  6'h1B: bus_rdata <= {16'd0, tri_step};
                  6'h1C: bus_rdata <= {16'd0, tri_amp};
                  6'h1D: bus_rdata <= {14'd0, pre_k1};
                  6'h1E: bus_rdata <= {14'd0, pre_k2};
                  6'h1F: bus_rdata <= {27'd0, pre_leak};
                  6'h20: bus_rdata <= {20'd0, raw_frames_m1, 5'd0, raw_done, ring_freeze, raw_busy | raw_arm};
                  6'h21: bus_rdata <= ring_cnt;
                  6'h23: bus_rdata <= cap_cnt;
                  6'h24: bus_rdata <= {{18{in_off[13]}}, in_off};
                  6'h25: bus_rdata <= {16'd0, tag_holdoff, 6'd0, tag_neg, tag_en};
                  6'h26: bus_rdata <= {2'd0, tag_rearm, 2'd0, tag_thr};
                  6'h27: bus_rdata <= tag_cnt;
                  default: bus_rdata <= 32'd0;
                endcase
          4'h2: bus_rdata <= (b_addr[6:2] < 5'd20) ? {16'd0, prep[b_addr[8:7]*20 + b_addr[6:2]]} : 32'd0;
          4'h5: bus_rdata <= b_addr[15] ? {{16{ring_y_q[15]}}, ring_y_q} : {{14{ring_a_q[17]}}, ring_a_q};
          4'h6: bus_rdata <= {{18{raw_q[13]}}, raw_q};
          4'h7, 4'h8: bus_rdata <= b_addr[2] ? tag_q1 : tag_q0;
          default: bus_rdata <= 32'd0;
        endcase
      end
    end
  end
endmodule

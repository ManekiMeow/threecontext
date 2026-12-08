// Bin integrator: 20 bins of 5 samples each, starting at `start` (the sample present with `start` is sample 0 of
// bin 0). Each bin gives a_i = sat18( (sum_s tpl[s] * x_s) >>> a_shift ), tpl[s] signed Q1.15.
// Pipeline (for 125 MHz): 0 sample and weight registered together, 1 multiply, 2 accumulate, 3 shift, 4 saturate.
`timescale 1ns / 1ps
module h33_in (
  input  wire               clk,
  input  wire               rst,
  input  wire               start,
  input  wire signed [13:0] x,
  input  wire [79:0]        tpl,       // {tpl[4], ..., tpl[0]}, 16 bit each
  input  wire [4:0]         a_shift,
  output reg                a_valid,
  output reg  [4:0]         a_idx,
  output reg  signed [17:0] a
);
  reg       active;
  reg [2:0] s;
  reg [4:0] b;
  wire       cur_v = start | active;
  wire [2:0] cs    = start ? 3'd0 : s;
  wire [4:0] cb    = start ? 5'd0 : b;

  reg               p0_v;              // stage 0: the sample and its weight, kept together
  reg        [2:0]  p0_s;
  reg        [4:0]  p0_b;
  reg signed [13:0] p0_x;
  reg signed [15:0] p0_t;
  reg               p_v;               // stage 1: product
  reg        [2:0]  p_s;
  reg        [4:0]  p_b;
  reg signed [29:0] prod;
  reg signed [33:0] acc;               // stage 2: running sum; at a bin's last sample it goes to q_sum
  reg               q_v;
  reg        [4:0]  q_b;
  reg signed [33:0] q_sum;
  reg               r_v;               // stage 3: shifted
  reg        [4:0]  r_b;
  reg signed [33:0] r_sh;
  wire signed [33:0] acc_next = (p_s == 3'd0) ? prod : acc + prod;

  always @(posedge clk) begin
    if (rst) begin
      active <= 1'b0; s <= 3'd0; b <= 5'd0;
      p0_v <= 1'b0; p0_s <= 3'd0; p0_b <= 5'd0; p0_x <= 14'sd0; p0_t <= 16'sd0;
      p_v <= 1'b0; p_s <= 3'd0; p_b <= 5'd0; prod <= 30'sd0; acc <= 34'sd0;
      q_v <= 1'b0; q_b <= 5'd0; q_sum <= 34'sd0; r_v <= 1'b0; r_b <= 5'd0; r_sh <= 34'sd0;
      a_valid <= 1'b0; a_idx <= 5'd0; a <= 18'sd0;
    end else begin
      // sample counter
      if (cur_v) begin
        if (cs == 3'd4) begin
          s <= 3'd0;
          if (cb == 5'd19) active <= 1'b0;
          else begin b <= cb + 5'd1; active <= 1'b1; end
        end else begin
          s <= cs + 3'd1; b <= cb; active <= 1'b1;
        end
      end
      p0_v <= cur_v; p0_s <= cs; p0_b <= cb; p0_x <= x; p0_t <= $signed(tpl[cs*16 +: 16]);
      p_v  <= p0_v;  p_s  <= p0_s; p_b <= p0_b; prod <= p0_x * p0_t;
      if (p_v) acc <= acc_next;
      q_v <= p_v && p_s == 3'd4;
      q_b <= p_b;
      if (p_v && p_s == 3'd4) q_sum <= acc_next;
      r_v  <= q_v; r_b <= q_b; r_sh <= q_sum >>> a_shift;
      a_valid <= r_v;
      a_idx   <= r_b;
      if (r_v) a <= (r_sh >  34'sd131071) ?  18'sd131071 :
                    (r_sh < -34'sd131072) ? -18'sd131072 : r_sh[17:0];
    end
  end
endmodule

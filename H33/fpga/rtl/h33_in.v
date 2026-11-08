// Bin integrator: 20 bins of 5 samples each, starting at `start` (the sample present with `start` is sample 0 of
// bin 0). Each bin gives a_i = sat18( (sum_s tpl[s] * x_s) >>> a_shift ), tpl[s] signed Q1.15.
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

  reg               p_v;
  reg        [2:0]  p_s;
  reg        [4:0]  p_b;
  reg signed [29:0] prod;
  reg signed [33:0] acc;
  wire signed [33:0] acc_next = (p_s == 3'd0) ? prod : acc + prod;
  wire signed [33:0] shifted  = acc_next >>> a_shift;

  always @(posedge clk) begin
    if (rst) begin
      active <= 1'b0; s <= 3'd0; b <= 5'd0;
      p_v <= 1'b0; p_s <= 3'd0; p_b <= 5'd0; prod <= 30'sd0; acc <= 34'sd0;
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
      // multiply (stage 1), accumulate (stage 2), output (stage 3)
      p_v  <= cur_v;
      p_s  <= cs;
      p_b  <= cb;
      prod <= x * $signed(tpl[cs*16 +: 16]);
      if (p_v) acc <= acc_next;
      if (p_v && p_s == 3'd4) begin
        a_valid <= 1'b1;
        a_idx   <= p_b;
        a       <= (shifted >  34'sd131071) ?  18'sd131071 :
                   (shifted < -34'sd131072) ? -18'sd131072 : shifted[17:0];
      end else begin
        a_valid <= 1'b0;
      end
    end
  end
endmodule

// Streaming 20x20 matrix multiply: y_j = sat16( (sum_i U[j][i] * a_i) >>> y_shift ).
// As each a_i arrives, all 20 rows multiply-accumulate in parallel (20 DSP48 slices). Coefficients are signed
// 18 bit, stored per row in a small RAM addressed by {slot[1:0], i[4:0]} (4 matrix slots).
// bypass = 1 replaces U by 2^16 * identity.
// Pipeline (for 125 MHz): 0 -> 1 coefficient read, 2 coefficient and a registered, 3 multiply, 4 accumulate,
// 5 shift, then saturate into y (y_valid).
`timescale 1ns / 1ps
module h33_mac (
  input  wire               clk,
  input  wire               rst,
  input  wire               a_valid,
  input  wire [4:0]         a_idx,
  input  wire signed [17:0] a,
  input  wire [1:0]         slot,      // must be stable during a capture
  input  wire               bypass,
  input  wire [5:0]         y_shift,
  // coefficient write port
  input  wire               cw_we,
  input  wire [1:0]         cw_slot,
  input  wire [4:0]         cw_row,
  input  wire [4:0]         cw_col,
  input  wire [17:0]        cw_data,
  // result
  output reg                y_valid,
  output wire [319:0]       y          // {y[19], ..., y[0]}, signed 16 bit each
);
  (* max_fanout = 40 *) reg d1_v, d2_v;     // clock enables of 20 coefficient registers and multipliers: replicate
  reg               d3_v, d4_v, d5_v;
  reg        [4:0]  d1_i, d2_i, d3_i;
  reg signed [17:0] d1_a, d2_a;
  reg               d4_last, d5_last;
  wire [17:0] coef [0:19];
  reg  signed [17:0] c_r  [0:19];
  reg  signed [35:0] prod [0:19];
  reg  signed [47:0] acc  [0:19];
  reg  signed [47:0] shr  [0:19];
  reg  signed [15:0] yr   [0:19];

  genvar j;
  generate
    for (j = 0; j < 20; j = j + 1) begin : row
      h33_sdpram #(.DW(18), .AW(7)) cmem (
        .clk   (clk),
        .we    (cw_we && cw_row == j),
        .waddr ({cw_slot, cw_col}),
        .wdata (cw_data),
        .raddr ({slot, a_idx}),
        .rdata (coef[j])
      );
      wire signed [17:0] c = bypass ? ((d1_i == j) ? 18'sd65536 : 18'sd0) : $signed(coef[j]);
      assign y[16*j +: 16] = yr[j];
      always @(posedge clk) begin
        if (rst) begin
          c_r[j] <= 18'sd0; prod[j] <= 36'sd0; acc[j] <= 48'sd0; shr[j] <= 48'sd0; yr[j] <= 16'sd0;
        end else begin
          if (d1_v) c_r[j]  <= c;
          if (d2_v) prod[j] <= d2_a * c_r[j];
          if (d3_v) acc[j]  <= (d3_i == 5'd0) ? prod[j] : acc[j] + prod[j];
          if (d4_v && d4_last) shr[j] <= acc[j] >>> y_shift;
          if (d5_v && d5_last)
            yr[j] <= (shr[j] >  48'sd32767) ?  16'sd32767 :
                     (shr[j] < -48'sd32768) ? -16'sd32768 : shr[j][15:0];
        end
      end
    end
  endgenerate

  always @(posedge clk) begin
    if (rst) begin
      d1_v <= 1'b0; d2_v <= 1'b0; d3_v <= 1'b0; d4_v <= 1'b0; d5_v <= 1'b0; d4_last <= 1'b0; d5_last <= 1'b0;
      d1_i <= 5'd0; d2_i <= 5'd0; d3_i <= 5'd0; d1_a <= 18'sd0; d2_a <= 18'sd0; y_valid <= 1'b0;
    end else begin
      d1_v <= a_valid; d1_i <= a_idx; d1_a <= a;
      d2_v <= d1_v;    d2_i <= d1_i;  d2_a <= d1_a;
      d3_v <= d2_v;    d3_i <= d2_i;
      d4_v <= d3_v;    d4_last <= (d3_i == 5'd19);
      d5_v <= d4_v;    d5_last <= d4_last;
      y_valid <= d5_v && d5_last;
    end
  end
endmodule

// Simple dual-port RAM: one synchronous write port, one registered read port, one clock.
// Vivado infers block RAM or distributed RAM depending on size.
`timescale 1ns / 1ps
module h33_sdpram #(
  parameter DW = 16,
  parameter AW = 7
) (
  input  wire          clk,
  input  wire          we,
  input  wire [AW-1:0] waddr,
  input  wire [DW-1:0] wdata,
  input  wire [AW-1:0] raddr,
  output reg  [DW-1:0] rdata
);
  reg [DW-1:0] mem [0:(1<<AW)-1];
  integer k;
  initial begin
    for (k = 0; k < (1<<AW); k = k + 1) mem[k] = {DW{1'b0}};
    rdata = {DW{1'b0}};
  end
  always @(posedge clk) begin
    if (we) mem[waddr] <= wdata;
    rdata <= mem[raddr];
  end
endmodule

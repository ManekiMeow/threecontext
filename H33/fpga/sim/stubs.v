// Behavioural stand-ins for the Xilinx primitives and the PS block design, for lint and simulation only.
// Vivado uses its own UNISIM library and the generated block design instead.
// verilator lint_off BLKSEQ
`timescale 1ns / 1ps
module IBUFDS (input wire I, input wire IB, output wire O);
  assign O = I;
endmodule

module BUFG (input wire I, output wire O);
  assign O = I;
endmodule

module ODDR #(parameter DDR_CLK_EDGE = "OPPOSITE_EDGE", parameter INIT = 1'b0, parameter SRTYPE = "SYNC") (
  output reg Q, input wire C, input wire CE, input wire D1, input wire D2, input wire R, input wire S);
  initial Q = INIT;
  always @(posedge C) if (R) Q <= 1'b0; else if (CE) Q <= D1;
  always @(negedge C) if (R) Q <= 1'b0; else if (CE) Q <= D2;
endmodule

// PLL model: every output follows CLKIN1 (enough for lint and for the core-level checks); LOCKED after 20 cycles.
module PLLE2_ADV #(
  parameter BANDWIDTH = "OPTIMIZED", parameter COMPENSATION = "ZHOLD", parameter integer DIVCLK_DIVIDE = 1,
  parameter integer CLKFBOUT_MULT = 8, parameter real CLKFBOUT_PHASE = 0.0,
  parameter integer CLKOUT0_DIVIDE = 1, parameter real CLKOUT0_PHASE = 0.0, parameter real CLKOUT0_DUTY_CYCLE = 0.5,
  parameter integer CLKOUT1_DIVIDE = 1, parameter real CLKOUT1_PHASE = 0.0, parameter real CLKOUT1_DUTY_CYCLE = 0.5,
  parameter integer CLKOUT2_DIVIDE = 1, parameter real CLKOUT2_PHASE = 0.0, parameter real CLKOUT2_DUTY_CYCLE = 0.5,
  parameter integer CLKOUT3_DIVIDE = 1, parameter real CLKOUT3_PHASE = 0.0, parameter real CLKOUT3_DUTY_CYCLE = 0.5,
  parameter integer CLKOUT4_DIVIDE = 1, parameter integer CLKOUT5_DIVIDE = 1,
  parameter real CLKIN1_PERIOD = 8.0, parameter real REF_JITTER1 = 0.01
) (
  output wire CLKFBOUT, input wire CLKFBIN, input wire CLKIN1, input wire CLKIN2, input wire CLKINSEL,
  output wire CLKOUT0, output wire CLKOUT1, output wire CLKOUT2, output wire CLKOUT3, output wire CLKOUT4,
  output wire CLKOUT5,
  input wire [6:0] DADDR, input wire DCLK, input wire DEN, input wire [15:0] DI, output wire [15:0] DO,
  output wire DRDY, input wire DWE, output reg LOCKED, input wire PWRDWN, input wire RST
);
  assign {CLKFBOUT, CLKOUT0, CLKOUT1, CLKOUT2, CLKOUT3, CLKOUT4, CLKOUT5} = {7{CLKIN1}};
  assign DO = 16'h0; assign DRDY = 1'b0;
  integer n;
  initial begin LOCKED = 1'b0; n = 0; end
  always @(posedge CLKIN1 or posedge RST)
    if (RST) begin n <= 0; LOCKED <= 1'b0; end
    else if (n < 20) n <= n + 1; else LOCKED <= 1'b1;
endmodule

// Block design "system": FCLK0 and an idle AXI master, so the top level elaborates.
module system (
  inout wire [53:0] FIXED_IO_mio, inout wire FIXED_IO_ps_clk, inout wire FIXED_IO_ps_porb,
  inout wire FIXED_IO_ps_srstb, inout wire FIXED_IO_ddr_vrn, inout wire FIXED_IO_ddr_vrp,
  inout wire [14:0] DDR_addr, inout wire [2:0] DDR_ba, inout wire DDR_cas_n, inout wire DDR_ck_n,
  inout wire DDR_ck_p, inout wire DDR_cke, inout wire DDR_cs_n, inout wire [3:0] DDR_dm, inout wire [31:0] DDR_dq,
  inout wire [3:0] DDR_dqs_n, inout wire [3:0] DDR_dqs_p, inout wire DDR_odt, inout wire DDR_ras_n,
  inout wire DDR_reset_n, inout wire DDR_we_n,
  output reg FCLK_CLK0, output reg FCLK_RESET0_N, input wire M_AXI_GP0_ACLK,
  output wire [11:0] M_AXI_GP0_awid, output wire [31:0] M_AXI_GP0_awaddr, output wire [3:0] M_AXI_GP0_awlen,
  output wire [2:0] M_AXI_GP0_awsize, output wire [1:0] M_AXI_GP0_awburst, output wire [1:0] M_AXI_GP0_awlock,
  output wire [3:0] M_AXI_GP0_awcache, output wire [2:0] M_AXI_GP0_awprot, output wire [3:0] M_AXI_GP0_awqos,
  output wire M_AXI_GP0_awvalid, input wire M_AXI_GP0_awready,
  output wire [11:0] M_AXI_GP0_wid, output wire [31:0] M_AXI_GP0_wdata, output wire [3:0] M_AXI_GP0_wstrb,
  output wire M_AXI_GP0_wlast, output wire M_AXI_GP0_wvalid, input wire M_AXI_GP0_wready,
  input wire [11:0] M_AXI_GP0_bid, input wire [1:0] M_AXI_GP0_bresp, input wire M_AXI_GP0_bvalid,
  output wire M_AXI_GP0_bready,
  output wire [11:0] M_AXI_GP0_arid, output wire [31:0] M_AXI_GP0_araddr, output wire [3:0] M_AXI_GP0_arlen,
  output wire [2:0] M_AXI_GP0_arsize, output wire [1:0] M_AXI_GP0_arburst, output wire [1:0] M_AXI_GP0_arlock,
  output wire [3:0] M_AXI_GP0_arcache, output wire [2:0] M_AXI_GP0_arprot, output wire [3:0] M_AXI_GP0_arqos,
  output wire M_AXI_GP0_arvalid, input wire M_AXI_GP0_arready,
  input wire [11:0] M_AXI_GP0_rid, input wire [31:0] M_AXI_GP0_rdata, input wire [1:0] M_AXI_GP0_rresp,
  input wire M_AXI_GP0_rlast, input wire M_AXI_GP0_rvalid, output wire M_AXI_GP0_rready
);
  initial begin FCLK_CLK0 = 1'b0; FCLK_RESET0_N = 1'b0; #100 FCLK_RESET0_N = 1'b1; end
  always #4 FCLK_CLK0 = ~FCLK_CLK0;
  assign {M_AXI_GP0_awid, M_AXI_GP0_awaddr, M_AXI_GP0_awlen, M_AXI_GP0_awsize, M_AXI_GP0_awburst,
          M_AXI_GP0_awlock, M_AXI_GP0_awcache, M_AXI_GP0_awprot, M_AXI_GP0_awqos, M_AXI_GP0_awvalid} = 0;
  assign {M_AXI_GP0_wid, M_AXI_GP0_wdata, M_AXI_GP0_wstrb, M_AXI_GP0_wlast, M_AXI_GP0_wvalid} = 0;
  assign M_AXI_GP0_bready = 1'b1;
  assign {M_AXI_GP0_arid, M_AXI_GP0_araddr, M_AXI_GP0_arlen, M_AXI_GP0_arsize, M_AXI_GP0_arburst,
          M_AXI_GP0_arlock, M_AXI_GP0_arcache, M_AXI_GP0_arprot, M_AXI_GP0_arqos, M_AXI_GP0_arvalid} = 0;
  assign M_AXI_GP0_rready = 1'b1;
endmodule

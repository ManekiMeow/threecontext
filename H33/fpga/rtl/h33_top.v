// Top level for the Red Pitaya STEMlab 125-14 Gen 1 (Zynq 7010), H33 experiment.
// Pin names follow H33/fpga/build/h33.xdc (taken from Red Pitaya's sdc/red_pitaya.xdc).
//   IN1  = ADC channel A,  OUT1 = DAC channel A,  OUT2 = DAC channel B,  IN2 = ADC channel B (raw capture only).
//   DIO1_P (E1, exp_p_io[1]) = hold input,  DIO0_P (E1, exp_p_io[0]) = 1 MHz sync output.
// Clocking as in Red Pitaya's design: the ADC clock pins (125 MHz, here from the external PLL) feed a PLLE2 that
// makes the logic clock (125 MHz) and the DAC clocks (125 MHz, 250 MHz, 250 MHz -45 deg). Register access runs on
// the PS clock FCLK0 and crosses into the logic clock in h33_axi_bridge.
`timescale 1ns / 1ps
module h33_top (
  // PS
  inout  wire [53:0] FIXED_IO_mio,
  inout  wire        FIXED_IO_ps_clk,
  inout  wire        FIXED_IO_ps_porb,
  inout  wire        FIXED_IO_ps_srstb,
  inout  wire        FIXED_IO_ddr_vrn,
  inout  wire        FIXED_IO_ddr_vrp,
  inout  wire [14:0] DDR_addr,
  inout  wire [2:0]  DDR_ba,
  inout  wire        DDR_cas_n,
  inout  wire        DDR_ck_n,
  inout  wire        DDR_ck_p,
  inout  wire        DDR_cke,
  inout  wire        DDR_cs_n,
  inout  wire [3:0]  DDR_dm,
  inout  wire [31:0] DDR_dq,
  inout  wire [3:0]  DDR_dqs_n,
  inout  wire [3:0]  DDR_dqs_p,
  inout  wire        DDR_odt,
  inout  wire        DDR_ras_n,
  inout  wire        DDR_reset_n,
  inout  wire        DDR_we_n,
  // ADC
  input  wire [15:0] adc_dat_a_i,
  input  wire [15:0] adc_dat_b_i,
  input  wire [1:0]  adc_clk_i,      // [1] = p, [0] = n
  output wire [1:0]  adc_clk_o,
  output wire        adc_cdcs_o,
  // DAC
  output wire [13:0] dac_dat_o,
  output wire        dac_wrt_o,
  output wire        dac_sel_o,
  output wire        dac_clk_o,
  output wire        dac_rst_o,
  // extension connector E1
  input  wire        dio1_p_i,       // hold
  output reg         dio0_p_o,       // sync
  // LEDs
  output wire [7:0]  led_o
);
  // ------------------------------------------------------------------ PS (block design "system")
  wire        fclk0, frstn0;
  wire [11:0] awid, arid, bid, rid, wid;
  wire [31:0] awaddr, araddr, wdata, rdata;
  wire [3:0]  awlen, arlen, wstrb, awcache, arcache, awqos, arqos;
  wire [2:0]  awsize, arsize, awprot, arprot;
  wire [1:0]  awburst, arburst, awlock, arlock, bresp, rresp;
  wire        awvalid, awready, wvalid, wready, wlast, bvalid, bready, arvalid, arready, rvalid, rready, rlast;

  system system_i (
    .FIXED_IO_mio(FIXED_IO_mio), .FIXED_IO_ps_clk(FIXED_IO_ps_clk), .FIXED_IO_ps_porb(FIXED_IO_ps_porb),
    .FIXED_IO_ps_srstb(FIXED_IO_ps_srstb), .FIXED_IO_ddr_vrn(FIXED_IO_ddr_vrn), .FIXED_IO_ddr_vrp(FIXED_IO_ddr_vrp),
    .DDR_addr(DDR_addr), .DDR_ba(DDR_ba), .DDR_cas_n(DDR_cas_n), .DDR_ck_n(DDR_ck_n), .DDR_ck_p(DDR_ck_p),
    .DDR_cke(DDR_cke), .DDR_cs_n(DDR_cs_n), .DDR_dm(DDR_dm), .DDR_dq(DDR_dq), .DDR_dqs_n(DDR_dqs_n),
    .DDR_dqs_p(DDR_dqs_p), .DDR_odt(DDR_odt), .DDR_ras_n(DDR_ras_n), .DDR_reset_n(DDR_reset_n), .DDR_we_n(DDR_we_n),
    .FCLK_CLK0(fclk0), .FCLK_RESET0_N(frstn0), .M_AXI_GP0_ACLK(fclk0),
    .M_AXI_GP0_awid(awid), .M_AXI_GP0_awaddr(awaddr), .M_AXI_GP0_awlen(awlen), .M_AXI_GP0_awsize(awsize),
    .M_AXI_GP0_awburst(awburst), .M_AXI_GP0_awlock(awlock), .M_AXI_GP0_awcache(awcache),
    .M_AXI_GP0_awprot(awprot), .M_AXI_GP0_awqos(awqos), .M_AXI_GP0_awvalid(awvalid), .M_AXI_GP0_awready(awready),
    .M_AXI_GP0_wid(wid), .M_AXI_GP0_wdata(wdata), .M_AXI_GP0_wstrb(wstrb), .M_AXI_GP0_wlast(wlast),
    .M_AXI_GP0_wvalid(wvalid), .M_AXI_GP0_wready(wready),
    .M_AXI_GP0_bid(bid), .M_AXI_GP0_bresp(bresp), .M_AXI_GP0_bvalid(bvalid), .M_AXI_GP0_bready(bready),
    .M_AXI_GP0_arid(arid), .M_AXI_GP0_araddr(araddr), .M_AXI_GP0_arlen(arlen), .M_AXI_GP0_arsize(arsize),
    .M_AXI_GP0_arburst(arburst), .M_AXI_GP0_arlock(arlock), .M_AXI_GP0_arcache(arcache),
    .M_AXI_GP0_arprot(arprot), .M_AXI_GP0_arqos(arqos), .M_AXI_GP0_arvalid(arvalid), .M_AXI_GP0_arready(arready),
    .M_AXI_GP0_rid(rid), .M_AXI_GP0_rdata(rdata), .M_AXI_GP0_rresp(rresp), .M_AXI_GP0_rlast(rlast),
    .M_AXI_GP0_rvalid(rvalid), .M_AXI_GP0_rready(rready)
  );

  // ------------------------------------------------------------------ clocks
  wire adc_clk_in, clk_fb, clk_fb_buf, pll_clk, pll_dac_1x, pll_dac_2x, pll_dac_2p, pll_locked;
  wire clk, dac_clk_1x, dac_clk_2x, dac_clk_2p;
  IBUFDS i_clk (.I(adc_clk_i[1]), .IB(adc_clk_i[0]), .O(adc_clk_in));
  PLLE2_ADV #(
    .BANDWIDTH("OPTIMIZED"), .COMPENSATION("ZHOLD"), .DIVCLK_DIVIDE(1),
    .CLKFBOUT_MULT(8), .CLKFBOUT_PHASE(0.0),
    .CLKOUT0_DIVIDE(8), .CLKOUT0_PHASE(0.0),   .CLKOUT0_DUTY_CYCLE(0.5),   // logic, 125 MHz
    .CLKOUT1_DIVIDE(8), .CLKOUT1_PHASE(0.0),   .CLKOUT1_DUTY_CYCLE(0.5),   // DAC 1x, 125 MHz
    .CLKOUT2_DIVIDE(4), .CLKOUT2_PHASE(0.0),   .CLKOUT2_DUTY_CYCLE(0.5),   // DAC 2x, 250 MHz
    .CLKOUT3_DIVIDE(4), .CLKOUT3_PHASE(-45.0), .CLKOUT3_DUTY_CYCLE(0.5),   // DAC 2x, 250 MHz, -45 deg
    .CLKOUT4_DIVIDE(4), .CLKOUT5_DIVIDE(4),
    .CLKIN1_PERIOD(8.0), .REF_JITTER1(0.010)
  ) pll (
    .CLKFBOUT(clk_fb), .CLKFBIN(clk_fb_buf), .CLKIN1(adc_clk_in), .CLKIN2(1'b0), .CLKINSEL(1'b1),
    .CLKOUT0(pll_clk), .CLKOUT1(pll_dac_1x), .CLKOUT2(pll_dac_2x), .CLKOUT3(pll_dac_2p), .CLKOUT4(), .CLKOUT5(),
    .DADDR(7'h0), .DCLK(1'b0), .DEN(1'b0), .DI(16'h0), .DO(), .DRDY(), .DWE(1'b0),
    .LOCKED(pll_locked), .PWRDWN(1'b0), .RST(!frstn0)
  );
  // Feedback through a BUFG, so that ZHOLD compensates the clock tree: the logic clock at the ADC input registers
  // is then aligned with the ADC clock pins, and the ADC data (valid from ~3.4 ns after the edge) are sampled
  // mid-eye. (Direct feedback left the clock ~4-6 ns late, on top of the data transition.)
  BUFG bufg_fb     (.I(clk_fb),     .O(clk_fb_buf));
  BUFG bufg_clk    (.I(pll_clk),    .O(clk));
  BUFG bufg_dac_1x (.I(pll_dac_1x), .O(dac_clk_1x));
  BUFG bufg_dac_2x (.I(pll_dac_2x), .O(dac_clk_2x));
  BUFG bufg_dac_2p (.I(pll_dac_2p), .O(dac_clk_2p));

  // resets: logic held in reset until 16 cycles after PLL lock
  reg [2:0] lock_sync;
  reg [4:0] rst_cnt;
  reg       rst;
  always @(posedge clk or negedge pll_locked) begin
    if (!pll_locked) begin
      lock_sync <= 3'd0; rst_cnt <= 5'd0; rst <= 1'b1;
    end else begin
      lock_sync <= {lock_sync[1:0], frstn0};
      if (!lock_sync[2]) begin rst_cnt <= 5'd0; rst <= 1'b1; end
      else if (rst_cnt != 5'd31) rst_cnt <= rst_cnt + 5'd1;
      else rst <= 1'b0;
    end
  end
  reg dac_rst;
  always @(posedge dac_clk_1x) dac_rst <= rst;

  // ------------------------------------------------------------------ ADC (IN1, IN2), as in Red Pitaya's top
  reg  [13:0] adc_raw, adc_raw_b;
  always @(posedge clk) begin adc_raw <= adc_dat_a_i[15:2]; adc_raw_b <= adc_dat_b_i[15:2]; end
  wire signed [13:0] adc_in  = {adc_raw[13], ~adc_raw[12:0]};
  wire signed [13:0] adc_in2 = {adc_raw_b[13], ~adc_raw_b[12:0]};
  ODDR i_adc_clk_p (.Q(adc_clk_o[0]), .D1(1'b1), .D2(1'b0), .C(clk), .CE(1'b1), .R(1'b0), .S(1'b0));
  ODDR i_adc_clk_n (.Q(adc_clk_o[1]), .D1(1'b0), .D2(1'b1), .C(clk), .CE(1'b1), .R(1'b0), .S(1'b0));
  assign adc_cdcs_o = 1'b1;

  // ------------------------------------------------------------------ bridge and core
  wire        c_req, c_we, c_ack, hold, frame_t, sync, timeout_seen;
  wire [19:0] c_addr;
  wire [31:0] c_wdata, c_rdata;
  wire signed [13:0] dac1, dac2;
  h33_axi_bridge u_bridge (
    .aclk(fclk0), .aresetn(frstn0),
    .awid(awid), .awaddr(awaddr), .awlen(awlen), .awvalid(awvalid), .awready(awready),
    .wdata(wdata), .wvalid(wvalid), .wready(wready),
    .bid(bid), .bresp(bresp), .bvalid(bvalid), .bready(bready),
    .arid(arid), .araddr(araddr), .arlen(arlen), .arvalid(arvalid), .arready(arready),
    .rid(rid), .rdata(rdata), .rresp(rresp), .rlast(rlast), .rvalid(rvalid), .rready(rready),
    .timeout_seen(timeout_seen),
    .clk(clk), .rst(rst), .c_req(c_req), .c_we(c_we), .c_addr(c_addr), .c_wdata(c_wdata),
    .c_rdata(c_rdata), .c_ack(c_ack));
  h33_core u_core (
    .clk(clk), .rst(rst), .adc_in(adc_in), .adc_in2(adc_in2), .hold_pin(dio1_p_i), .pll_locked(pll_locked),
    .dac1(dac1), .dac2(dac2), .sync_o(sync), .hold_o(hold), .frame_o(frame_t),
    .bus_req(c_req), .bus_we(c_we), .bus_addr(c_addr), .bus_wdata(c_wdata), .bus_rdata(c_rdata), .bus_ack(c_ack));
  always @(posedge clk) dio0_p_o <= sync;

  // ------------------------------------------------------------------ DAC (OUT1 = A, OUT2 = B), as in Red Pitaya's top
  reg [13:0] dac_dat_a, dac_dat_b;
  always @(posedge dac_clk_1x) begin
    dac_dat_a <= {dac1[13], ~dac1[12:0]};
    dac_dat_b <= {dac2[13], ~dac2[12:0]};
  end
  ODDR oddr_dac_clk (.Q(dac_clk_o), .D1(1'b0), .D2(1'b1), .C(dac_clk_2p), .CE(1'b1), .R(1'b0), .S(1'b0));
  ODDR oddr_dac_wrt (.Q(dac_wrt_o), .D1(1'b0), .D2(1'b1), .C(dac_clk_2x), .CE(1'b1), .R(1'b0), .S(1'b0));
  ODDR oddr_dac_sel (.Q(dac_sel_o), .D1(1'b1), .D2(1'b0), .C(dac_clk_1x), .CE(1'b1), .R(dac_rst), .S(1'b0));
  ODDR oddr_dac_rst (.Q(dac_rst_o), .D1(dac_rst), .D2(dac_rst), .C(dac_clk_1x), .CE(1'b1), .R(1'b0), .S(1'b0));
  genvar i;
  generate
    for (i = 0; i < 14; i = i + 1) begin : dac_oddr
      ODDR oddr_dac_dat (.Q(dac_dat_o[i]), .D1(dac_dat_b[i]), .D2(dac_dat_a[i]), .C(dac_clk_1x), .CE(1'b1),
                         .R(dac_rst), .S(1'b0));
    end
  endgenerate

  // ------------------------------------------------------------------ LEDs
  reg [19:0] blink;
  reg        frame_d;
  always @(posedge clk) begin
    frame_d <= frame_t;
    if (frame_t != frame_d) blink <= blink + 20'd1;    // ~0.5 Hz at 1 MHz frames
  end
  assign led_o = {4'd0, timeout_seen, blink[19], hold, pll_locked};
endmodule

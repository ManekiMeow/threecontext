// Testbench for h33_axi_bridge + h33_core: AXI3 on a 100 MHz clock, core on 125 MHz (asynchronous).
// Checks single writes/reads, a 4-beat INCR burst read, a 2-beat burst write, and the timeout when the core clock
// stops. Prints PASS/FAIL lines; run with: iverilog -g2012 -s tb_axi sim/tb_axi.v rtl/*.v (minus h33_top.v)
`timescale 1ns / 1ps
module tb_axi;
  reg aclk = 0, clk = 0, aresetn = 0, rst = 1, clk_en = 1;
  always #5 aclk = ~aclk;
  always #4 if (clk_en) clk = ~clk;

  reg  [11:0] awid = 0, arid = 0;
  reg  [31:0] awaddr = 0, araddr = 0, wdata = 0;
  reg  [3:0]  awlen = 0, arlen = 0;
  reg         awvalid = 0, wvalid = 0, bready = 1, arvalid = 0, rready = 1;
  wire        awready, wready, bvalid, arready, rvalid, rlast, timeout_seen;
  wire [11:0] bid, rid;
  wire [1:0]  bresp, rresp;
  wire [31:0] rdata;
  wire        c_req, c_we, c_ack;
  wire [19:0] c_addr;
  wire [31:0] c_wdata, c_rdata;
  wire signed [13:0] dac1, dac2;
  wire sync_o, hold_o, frame_o;

  h33_axi_bridge br (
    .aclk(aclk), .aresetn(aresetn), .awid(awid), .awaddr(awaddr), .awlen(awlen), .awvalid(awvalid),
    .awready(awready), .wdata(wdata), .wvalid(wvalid), .wready(wready), .bid(bid), .bresp(bresp), .bvalid(bvalid),
    .bready(bready), .arid(arid), .araddr(araddr), .arlen(arlen), .arvalid(arvalid), .arready(arready), .rid(rid),
    .rdata(rdata), .rresp(rresp), .rlast(rlast), .rvalid(rvalid), .rready(rready), .timeout_seen(timeout_seen),
    .clk(clk), .rst(rst), .c_req(c_req), .c_we(c_we), .c_addr(c_addr), .c_wdata(c_wdata), .c_rdata(c_rdata),
    .c_ack(c_ack));
  h33_core core (
    .clk(clk), .rst(rst), .adc_in(14'sd0), .adc_in2(14'sd0), .hold_pin(1'b0), .pll_locked(1'b1), .dac1(dac1), .dac2(dac2),
    .sync_o(sync_o), .hold_o(hold_o), .frame_o(frame_o), .bus_req(c_req), .bus_we(c_we), .bus_addr(c_addr),
    .bus_wdata(c_wdata), .bus_rdata(c_rdata), .bus_ack(c_ack));

  integer fails = 0;
  task chk(input [31:0] got, input [31:0] want, input [8*48-1:0] what);
    begin
      if (got === want) $display("  ok    %0s = %08x", what, got);
      else begin $display("  FAIL  %0s = %08x, expected %08x", what, got, want); fails = fails + 1; end
    end
  endtask

  task axi_write(input [31:0] ad, input [31:0] d0, input [31:0] d1, input [3:0] len);
    integer b;
    begin
      @(negedge aclk); awaddr = 32'h4000_0000 | ad; awlen = len; awid = 12'h5a5; awvalid = 1;
      @(posedge aclk); while (!awready) @(posedge aclk);
      @(negedge aclk); awvalid = 0;
      for (b = 0; b <= len; b = b + 1) begin
        @(negedge aclk); wdata = (b == 0) ? d0 : d1; wvalid = 1;
        @(posedge aclk); while (!wready) @(posedge aclk);
        @(negedge aclk); wvalid = 0;
      end
      @(posedge aclk); while (!bvalid) @(posedge aclk);
      chk({20'd0, bid}, 32'h5a5, "write response id");
    end
  endtask

  reg [31:0] rd [0:15];
  task axi_read(input [31:0] ad, input [3:0] len);
    integer b;
    begin
      @(negedge aclk); araddr = 32'h4000_0000 | ad; arlen = len; arid = 12'h3c3; arvalid = 1;
      @(posedge aclk); while (!arready) @(posedge aclk);
      @(negedge aclk); arvalid = 0;
      for (b = 0; b <= len; b = b + 1) begin
        @(posedge aclk); while (!rvalid) @(posedge aclk);
        rd[b] = rdata;
        if (rlast !== (b == len)) begin $display("  FAIL  rlast on beat %0d", b); fails = fails + 1; end
      end
    end
  endtask

  initial begin
    repeat (5) @(posedge aclk); aresetn = 1;
    repeat (5) @(posedge clk);  rst = 0;
    axi_read(32'h000, 0);                    chk(rd[0], 32'h4833_0003, "ID");
    axi_write(32'h024, 32'd77, 0, 0);
    axi_read(32'h024, 0);                    chk(rd[0], 32'd77, "IN_DELAY after write");
    axi_write(32'h030, 32'h1111, 32'h2222, 1); // 2-beat burst: TPL_OUT[0], TPL_OUT[1]
    axi_read(32'h030, 3);                    // 4-beat burst
    chk(rd[0], 32'h1111, "burst read beat 0");
    chk(rd[1], 32'h2222, "burst read beat 1");
    chk(rd[2], 32'h7fff, "burst read beat 2 (reset value)");
    chk(rd[3], 32'h7fff, "burst read beat 3 (reset value)");
    chk(rid, 32'h3c3, "read response id");
    // stop the core clock: the access must time out instead of hanging
    clk_en = 0;
    axi_read(32'h000, 0);                    chk(rd[0], 32'hDEADC10C, "read with the core clock stopped");
    chk({31'd0, timeout_seen}, 1, "timeout flag");
    clk_en = 1;
    repeat (20) @(posedge aclk);
    axi_read(32'h000, 0);                    chk(rd[0], 32'h4833_0003, "ID after the clock returns");
    axi_read(32'h024, 0);                    chk(rd[0], 32'd77, "IN_DELAY after the clock returns");
    if (fails) $display("AXI: %0d CHECK(S) FAILED", fails);
    else       $display("AXI: ALL CHECKS PASSED");
    $finish;
  end
endmodule

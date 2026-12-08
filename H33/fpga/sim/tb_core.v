// Testbench for h33_core: OUT1 is looped back into IN1 (delay LOOP samples) and the core is driven by a command file
// written by run_tb.py. With +optics the loop contains a model of the hardware between OUT1 and IN1: the 50 kHz
// AC coupling of the modulator input (first-order high-pass, tau = 3.18 us) and the field of an intensity modulator
// at null bias, E ~ sin(pi V / 2 Vpi) with Vpi = 3 V and DAC full scale 0.5 V, read out linearly by the homodyne.
// Without +optics the loop is a plain digital wire. OUT2 is looped back into IN2 (plain wire, same delay), which
// only the raw capture can see. +adc_off=<n> adds a DC offset of n codes to IN1 (saturated), as the ADC has one.
// Commands:
//   W <addr hex> <data hex>   register / memory write
//   R <addr hex>              read; the result goes to reads.txt
//   H <0|1>                   DIO1_P level
//   C <cycles dec>            run, logging every cycle to trace.txt: dac1 dac2 sync hold
`timescale 1ns / 1ps
module tb_core;
  parameter LOOP = 3;
  reg clk = 1'b0, rst = 1'b1, hold_pin = 1'b0;
  always #4 clk = ~clk;

  wire signed [13:0] dac1, dac2;
  wire sync_o, hold_o, frame_o;
  reg  signed [13:0] loop [0:LOOP-1];
  integer adc_dc = 0;
  initial if (!$value$plusargs("adc_off=%d", adc_dc)) adc_dc = 0;
  wire signed [15:0] adc_sum = loop[LOOP-1] + adc_dc;
  wire signed [13:0] adc_in = (adc_sum > 16'sd8191) ? 14'sd8191 : (adc_sum < -16'sd8192) ? -14'sd8192 : adc_sum[13:0];
  reg  signed [13:0] loop2 [0:LOOP-1];
  wire signed [13:0] adc_in2 = loop2[LOOP-1];
  integer i;
  reg optics = 1'b0;
  initial optics = $test$plusargs("optics");
  real hp_s = 0.0, hp_y, th, fld;
  real KT = 8.0e-9 / 3.18e-6, VPI = 3.0, VFS = 0.5, PI = 3.14159265358979;
  integer code;
  always @(posedge clk) begin
    if (optics) begin
      hp_y = $itor(dac1) - KT * hp_s;            // forward-Euler high-pass: y = x - (T/tau) sum_{m<n} y_m
      hp_s = hp_s + hp_y;
      th   = PI * (hp_y / 8191.0 * VFS) / (2.0 * VPI);
      fld  = $sin(th) / $sin(PI * VFS / (2.0 * VPI));
      code = $rtoi(fld * 8191.0 + ((fld >= 0.0) ? 0.5 : -0.5));
      loop[0] <= (code > 8191) ? 14'sd8191 : (code < -8192) ? -14'sd8192 : code;
    end else begin
      loop[0] <= dac1;
    end
    for (i = 1; i < LOOP; i = i + 1) loop[i] <= loop[i-1];
    loop2[0] <= dac2;
    for (i = 1; i < LOOP; i = i + 1) loop2[i] <= loop2[i-1];
  end
  initial for (i = 0; i < LOOP; i = i + 1) begin loop[i] = 14'sd0; loop2[i] = 14'sd0; end

  reg         req = 1'b0, we = 1'b0;
  reg  [19:0] addr = 20'd0;
  reg  [31:0] wdata = 32'd0;
  wire [31:0] rdata;
  wire        ack;
  h33_core dut (
    .clk(clk), .rst(rst), .adc_in(adc_in), .adc_in2(adc_in2), .hold_pin(hold_pin), .pll_locked(1'b1),
    .dac1(dac1), .dac2(dac2), .sync_o(sync_o), .hold_o(hold_o), .frame_o(frame_o),
    .bus_req(req), .bus_we(we), .bus_addr(addr), .bus_wdata(wdata), .bus_rdata(rdata), .bus_ack(ack));

  integer fc, ft, fr, n, cyc, rc;
  reg [7:0]  op;
  reg [31:0] a1, a2;
  reg        logging = 1'b0;
  integer    t = 0;
  always @(posedge clk) begin
    t <= t + 1;
    if (logging) $fwrite(ft, "%0d %0d %0d %0d %0d\n", t, dac1, dac2, sync_o, hold_o);
  end

  task bus(input w, input [19:0] ad, input [31:0] d);
    begin
      @(negedge clk); req = 1'b1; we = w; addr = ad; wdata = d;
      @(negedge clk); req = 1'b0;
      while (!ack) @(negedge clk);
      if (!w) $fwrite(fr, "%05x %08x\n", ad, rdata);
    end
  endtask

  initial begin
    fc = $fopen("cmds.txt", "r");
    ft = $fopen("trace.txt", "w");
    fr = $fopen("reads.txt", "w");
    repeat (10) @(posedge clk);
    rst = 1'b0;
    repeat (5) @(posedge clk);
    while (!$feof(fc)) begin
      rc = $fscanf(fc, " %c", op);
      if (rc == 1) begin
        case (op)
          "W": begin rc = $fscanf(fc, "%h %h", a1, a2); bus(1'b1, a1[19:0], a2); end
          "R": begin rc = $fscanf(fc, "%h", a1); bus(1'b0, a1[19:0], 32'd0); end
          "H": begin rc = $fscanf(fc, "%d", n); @(negedge clk); hold_pin = n[0]; end
          "C": begin rc = $fscanf(fc, "%d", n); logging = 1'b1; repeat (n) @(posedge clk); logging = 1'b0; end
          default: ;
        endcase
      end
    end
    $fclose(ft); $fclose(fr);
    $finish;
  end
endmodule

// AXI3 slave on the PS general-purpose port (M_AXI_GP0, clocked by FCLK0 = 125 MHz from the PS), bridged to the
// core's simple register bus in the ADC clock domain by a toggle handshake (request fields are held stable while a
// request is pending). Each beat of a burst becomes one 32-bit core access (INCR addressing). If the ADC clock is
// missing (no external clock, PLL unlocked) the access times out after 2048 FCLK cycles and returns 0xDEADC10C with
// an OKAY response, so a Linux process reading /dev/mem never hangs.
`timescale 1ns / 1ps
module h33_axi_bridge (
  // AXI3 slave (aclk domain)
  input  wire        aclk,
  input  wire        aresetn,
  input  wire [11:0] awid,
  input  wire [31:0] awaddr,
  input  wire [3:0]  awlen,
  input  wire        awvalid,
  output wire        awready,
  input  wire [31:0] wdata,
  input  wire        wvalid,
  output wire        wready,
  output reg  [11:0] bid,
  output wire [1:0]  bresp,
  output wire        bvalid,
  input  wire        bready,
  input  wire [11:0] arid,
  input  wire [31:0] araddr,
  input  wire [3:0]  arlen,
  input  wire        arvalid,
  output wire        arready,
  output reg  [11:0] rid,
  output reg  [31:0] rdata,
  output wire [1:0]  rresp,
  output wire        rlast,
  output wire        rvalid,
  input  wire        rready,
  output reg         timeout_seen,
  // core bus (clk domain)
  input  wire        clk,
  input  wire        rst,
  output reg         c_req,
  output reg         c_we,
  output reg  [19:0] c_addr,
  output reg  [31:0] c_wdata,
  input  wire [31:0] c_rdata,
  input  wire        c_ack
);
  localparam S_IDLE = 3'd0, S_WDAT = 3'd1, S_WREQ = 3'd2, S_BRSP = 3'd3, S_RREQ = 3'd4, S_RDAT = 3'd5;
  reg [2:0]  state;
  reg [3:0]  len, beat;
  reg [19:0] addr;
  reg [31:0] wbuf;
  reg        r_we;
  reg        req_tgl;
  reg [2:0]  ack_sync;
  reg [10:0] tmo;
  reg [31:0] rhold;                 // clk domain, stable when ack_sync == req_tgl
  reg [2:0]  req_sync;              // clk domain (declared here: ack_tgl is read in the aclk block below)
  reg        ack_tgl, busy, lvl;    // clk domain

  assign awready = (state == S_IDLE);
  assign arready = (state == S_IDLE) && !awvalid;
  assign wready  = (state == S_WDAT);
  assign bvalid  = (state == S_BRSP);
  assign bresp   = 2'b00;
  assign rvalid  = (state == S_RDAT);
  assign rresp   = 2'b00;
  assign rlast   = (beat == len);

  wire done = (ack_sync[2] == req_tgl);

  always @(posedge aclk) begin
    if (!aresetn) begin
      state <= S_IDLE; len <= 4'd0; beat <= 4'd0; addr <= 20'd0; wbuf <= 32'd0; r_we <= 1'b0;
      req_tgl <= 1'b0; ack_sync <= 3'd0; tmo <= 11'd0; bid <= 12'd0; rid <= 12'd0; rdata <= 32'd0;
      timeout_seen <= 1'b0;
    end else begin
      ack_sync <= {ack_sync[1:0], ack_tgl};
      case (state)
        S_IDLE: begin
          if (awvalid) begin
            bid <= awid; addr <= awaddr[19:0]; len <= awlen; beat <= 4'd0; state <= S_WDAT;
          end else if (arvalid) begin
            rid <= arid; addr <= araddr[19:0]; len <= arlen; beat <= 4'd0;
            r_we <= 1'b0; req_tgl <= ~req_tgl; tmo <= 11'd0; state <= S_RREQ;
          end
        end
        S_WDAT: if (wvalid) begin
          wbuf <= wdata; r_we <= 1'b1; req_tgl <= ~req_tgl; tmo <= 11'd0; state <= S_WREQ;
        end
        S_WREQ: begin
          tmo <= tmo + 11'd1;
          if (done || &tmo) begin
            if (!done) timeout_seen <= 1'b1;
            if (beat == len) state <= S_BRSP;
            else begin beat <= beat + 4'd1; addr <= addr + 20'd4; state <= S_WDAT; end
          end
        end
        S_BRSP: if (bready) state <= S_IDLE;
        S_RREQ: begin
          tmo <= tmo + 11'd1;
          if (done || &tmo) begin
            if (!done) timeout_seen <= 1'b1;
            rdata <= done ? rhold : 32'hDEADC10C;
            state <= S_RDAT;
          end
        end
        S_RDAT: if (rready) begin
          if (beat == len) state <= S_IDLE;
          else begin
            beat <= beat + 4'd1; addr <= addr + 20'd4;
            r_we <= 1'b0; req_tgl <= ~req_tgl; tmo <= 11'd0; state <= S_RREQ;
          end
        end
        default: state <= S_IDLE;
      endcase
    end
  end

  // ---------------------------------------------------------------- clk domain
  always @(posedge clk) begin
    if (rst) begin
      req_sync <= 3'd0; ack_tgl <= 1'b0; busy <= 1'b0; lvl <= 1'b0;
      c_req <= 1'b0; c_we <= 1'b0; c_addr <= 20'd0; c_wdata <= 32'd0; rhold <= 32'd0;
    end else begin
      req_sync <= {req_sync[1:0], req_tgl};
      c_req <= 1'b0;
      if (!busy && req_sync[2] != ack_tgl) begin
        c_req <= 1'b1; c_we <= r_we; c_addr <= addr; c_wdata <= wbuf;
        busy <= 1'b1; lvl <= req_sync[2];
      end else if (busy && c_ack) begin
        rhold <= c_rdata; ack_tgl <= lvl; busy <= 1'b0;
      end
    end
  end
endmodule

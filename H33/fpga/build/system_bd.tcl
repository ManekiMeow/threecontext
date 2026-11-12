# Block design "system" for h33_top: the Zynq PS7 with
#   * M_AXI_GP0 as an external AXI3 port, mapped at 0x4000_0000 (1 GB window, as in Red Pitaya's own design),
#   * FCLK_CLK0 (125 MHz) and FCLK_RESET0_N as outputs, M_AXI_GP0_ACLK as an input (h33_top feeds FCLK0 back),
#   * DDR and FIXED_IO made external.
# Only the PL bitstream is used: on Red Pitaya OS 2.0x it is loaded with fpgautil while Linux runs, so the PS
# settings (DDR, MIO) here do not configure anything. Written for Vivado 2024.2; it uses no version-specific IP
# revisions, so other recent versions should work too.
create_bd_design "system"

set ps [create_bd_cell -type ip -vlnv xilinx.com:ip:processing_system7 processing_system7]
set_property -dict [list \
  CONFIG.PCW_USE_M_AXI_GP0 {1} \
  CONFIG.PCW_FPGA_FCLK0_ENABLE {1} \
  CONFIG.PCW_EN_CLK0_PORT {1} \
  CONFIG.PCW_EN_RST0_PORT {1} \
  CONFIG.PCW_FPGA0_PERIPHERAL_FREQMHZ {125} \
] $ps
apply_bd_automation -rule xilinx.com:bd_rule:processing_system7 \
  -config {make_external "FIXED_IO, DDR" Master "Disable" Slave "Disable"} $ps

set m_axi [create_bd_intf_port -mode Master -vlnv xilinx.com:interface:aximm_rtl:1.0 M_AXI_GP0]
set_property -dict [list CONFIG.ADDR_WIDTH {32} CONFIG.DATA_WIDTH {32} CONFIG.FREQ_HZ {125000000} \
                         CONFIG.PROTOCOL {AXI3}] $m_axi
connect_bd_intf_net [get_bd_intf_pins processing_system7/M_AXI_GP0] $m_axi

set aclk [create_bd_port -dir I -type clk -freq_hz 125000000 M_AXI_GP0_ACLK]
set_property CONFIG.ASSOCIATED_BUSIF {M_AXI_GP0} $aclk
connect_bd_net $aclk [get_bd_pins processing_system7/M_AXI_GP0_ACLK]

create_bd_port -dir O -type clk FCLK_CLK0
connect_bd_net [get_bd_ports FCLK_CLK0] [get_bd_pins processing_system7/FCLK_CLK0]
create_bd_port -dir O -type rst FCLK_RESET0_N
connect_bd_net [get_bd_ports FCLK_RESET0_N] [get_bd_pins processing_system7/FCLK_RESET0_N]

assign_bd_address -offset 0x40000000 -range 0x40000000 \
  -target_address_space [get_bd_addr_spaces processing_system7/Data] [get_bd_addr_segs M_AXI_GP0/Reg] -force

validate_bd_design
save_bd_design

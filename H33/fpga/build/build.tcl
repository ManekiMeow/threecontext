# Build the H33 bitstream (Vivado 2024.2, project mode, batch).
#   cd H33/fpga && vivado -mode batch -nojournal -log out/vivado.log -source build/build.tcl
# or simply ./build/build.sh, which also runs bootgen to make the .bit.bin that Red Pitaya OS 2.0x loads.
# Output in H33/fpga/out: h33.bit, timing.rpt, utilization.rpt; the project itself in out/vivado.
set here [file dirname [file normalize [info script]]]
set root [file dirname $here]
set out  [file join $root out]
file mkdir $out

create_project -force h33 [file join $out vivado] -part xc7z010clg400-1
set_property target_language Verilog [current_project]

# PS block design (module "system", instantiated directly by h33_top)
source [file join $here system_bd.tcl]
generate_target all [get_files system.bd]

add_files -norecurse [glob [file join $root rtl *.v]]
add_files -fileset constrs_1 -norecurse [file join $here h33.xdc]
set_property top h33_top [current_fileset]
update_compile_order -fileset sources_1

launch_runs synth_1 -jobs 4
wait_on_run synth_1
if {[get_property PROGRESS [get_runs synth_1]] != "100%"} { error "synthesis failed, see out/vivado/h33.runs/synth_1" }

launch_runs impl_1 -to_step write_bitstream -jobs 4
wait_on_run impl_1
if {[get_property PROGRESS [get_runs impl_1]] != "100%"} { error "implementation failed, see out/vivado/h33.runs/impl_1" }

open_run impl_1
report_timing_summary -max_paths 20 -file [file join $out timing.rpt]
report_utilization -file [file join $out utilization.rpt]
set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
set whs [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -hold]]
puts "H33 build: worst setup slack $wns ns, worst hold slack $whs ns"
if {$wns < 0 || $whs < 0} { puts "WARNING: timing not met, see out/timing.rpt" }

file copy -force [file join $out vivado h33.runs impl_1 h33_top.bit] [file join $out h33.bit]
puts "H33 build: wrote [file join $out h33.bit]"

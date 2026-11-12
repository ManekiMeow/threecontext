#!/bin/sh
# Build the H33 FPGA image for Red Pitaya OS 2.0x: Vivado (bitstream), then bootgen (.bit.bin for fpgautil).
# Needs Vivado 2024.2 (vivado and bootgen on PATH, e.g. after `source /tools/Xilinx/Vivado/2024.2/settings64.sh`).
# Result: H33/fpga/out/h33.bit.bin
set -e
cd "$(dirname "$0")/.."
mkdir -p out
vivado -mode batch -nojournal -log out/vivado.log -source build/build.tcl
cd out
echo "all:{ h33.bit }" > h33.bif
bootgen -image h33.bif -arch zynq -process_bitstream bin -o h33.bit.bin -w
ls -l h33.bit h33.bit.bin
grep "H33 build" vivado.log

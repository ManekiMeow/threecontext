#!/bin/sh
# Lint all RTL (Verilator), then run both testbenches (Icarus Verilog). Exits non-zero on any failure.
# Needs: verilator, iverilog, python3 (or python) with numpy.
set -e
cd "$(dirname "$0")/.."
TMP=${TMPDIR:-/tmp}
PY=python3; "$PY" -c "import numpy" 2>/dev/null || PY=python    # (on Windows, python3 may be a Store stub)
RTL="rtl/h33_core.v rtl/h33_in.v rtl/h33_mac.v rtl/h33_outch.v rtl/h33_tag.v rtl/h33_sdpram.v rtl/h33_axi_bridge.v"
echo "== lint (verilator)"
verilator --lint-only -Wall -Wno-WIDTH -Wno-DECLFILENAME -Wno-UNUSEDSIGNAL -Wno-UNUSEDPARAM -Wno-PINCONNECTEMPTY \
  -Wno-MULTIDRIVEN -Wno-SYNCASYNCNET --timing --top-module h33_top rtl/h33_top.v $RTL sim/stubs.v
echo "   clean"
echo "== AXI bridge + core (iverilog)"
iverilog -g2012 -o "$TMP/h33_axi.vvp" -s tb_axi sim/tb_axi.v $RTL
vvp -n "$TMP/h33_axi.vvp" | tee "$TMP/h33_axi.log"
grep -q "ALL CHECKS PASSED" "$TMP/h33_axi.log"
echo "== core datapath, loopback scenarios (iverilog + numpy model)"
"$PY" sim/run_tb.py

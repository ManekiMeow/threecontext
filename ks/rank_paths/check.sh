#!/bin/sh
# Use Python with NumPy and assertions enabled.
set -eu
cd "$(dirname "$0")"
for name in angles finite cycle mixture pentagon direct_twist biplane parity13_check phase_check
do
    python3 "$name.py"
done

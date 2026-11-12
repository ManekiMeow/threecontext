#!/bin/sh
# Copy the image, driver and realization to a Red Pitaya and load the bitstream.
#   ./build/deploy.sh root@rp-xxxxxx.local
# On the board afterwards:  cd /root/h33 && python3 -c "from h33_pitaya import *; print(H33Pitaya().status())"
set -e
cd "$(dirname "$0")/.."
RP=${1:?usage: deploy.sh root@<red pitaya>}
ssh "$RP" mkdir -p /root/h33
scp out/h33.bit.bin sw/h33_pitaya.py ../H33_alt_balanced.npz "$RP":/root/h33/
ssh "$RP" "fpgautil -b /root/h33/h33.bit.bin && echo loaded"

#!/bin/sh
# Copy the image, driver (with h33_tags.py, which it imports and which must match the image's tag format), hardware
# test and realization to a Red Pitaya and load the bitstream.
#   ./build/deploy.sh root@rp-xxxxxx.local
# On the board afterwards:  cd /root/h33 && python3 -c "from h33_pitaya import *; print(H33Pitaya().status())"
set -e
cd "$(dirname "$0")/.."
RP=${1:?usage: deploy.sh root@<red pitaya>}
ssh "$RP" mkdir -p /root/h33
scp out/h33.bit.bin sw/h33_pitaya.py sw/h33_tags.py sw/h33_hwtest.py ../H33_alt_balanced.npz "$RP":/root/h33/
# fpgautil is in /opt/redpitaya/bin, which a non-interactive ssh shell does not have on its PATH
ssh "$RP" "PATH=\$PATH:/opt/redpitaya/bin fpgautil -b /root/h33/h33.bit.bin && echo loaded"

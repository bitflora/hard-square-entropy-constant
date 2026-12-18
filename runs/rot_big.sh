#!/bin/sh
# Rotated CTMRG to n = 10000: 704-bit to 4980, then 768-bit to 10000 (same
# sizes and precisions as the axis runs l11/l11g/l12). F is spilled to disk
# during the eigen phase to keep peak memory near 2 n^2 numbers.
cd "$(dirname "$0")/.."
export HSQ_SPILL="$(cygpath -w "$PWD")\runs\rot.spill"
(time ./runs/hsq_rot2.exe --rot 1 --gpu 1 --limbs 11 --sizes 2000,2400,2880,3460,4150,4980 --tol -195 \
  --resume runs/rot_l8.ckpt --checkpoint runs/rot_l11.ckpt --out runs/rot_l11.csv) > runs/rot_l11.log 2>&1 || exit 1
cp runs/rot_l11.ckpt runs/rot_l11_n4980.ckpt
(time ./runs/hsq_rot2.exe --rot 1 --gpu 1 --limbs 12 --sizes 4980,5980,7170,8300,10000 --tol -240 \
  --resume runs/rot_l11_n4980.ckpt --checkpoint runs/rot_l12.ckpt --out runs/rot_l12.csv) > runs/rot_l12.log 2>&1

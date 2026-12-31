# Hard-square entropy constant κ

κ = lim (number of independent sets of the n×n grid)^(1/n²) = 1.50304808247533226432…

This repo is a Rust implementation of Baxter's corner-transfer-matrix method,
in the CTMRG form of Nishino–Okunishi and Chan–Rechnitzer, in fixed-width
multiprecision arithmetic. It extends κ from the 87 correct decimals in the
literature to **175 decimals**. The first 120 take about an hour on a
12-core CPU. The last stretch (to n = 10 000 at 704/768-bit) took about 6.5 h,
with the multiprecision GEMMs, the Householder tridiagonalisation and the
eigenvector back-transform offloaded to an RTX 5080 (CUDA). The repo also
models the cost of going further:

```
κ = 1.5030480824 7533226432 2066329475 5536893857 8103861030 5062028101
      7359338503 9692344038 0463299567 8567766101 9224727949 1496909103
      8548158644 4696382127 4436896155 2406210405 2249543834 61229 …
```

These are well-converged numerical digits, not a rigorous enclosure; see
docs/RESULTS.md for the evidence.

* **Prior art:** [docs/LITERATURE.md](docs/LITERATURE.md). The record before
  this work was Chan & Rechnitzer 2014 (89-decimal lower bound, estimate good
  to 87), not Baxter's 43.
* **Results, convergence and cost model:** [docs/RESULTS.md](docs/RESULTS.md).
* **GPU offload design:** [docs/GPU_PLAN.md](docs/GPU_PLAN.md).
* **Is κ algebraic?** [docs/ALGEBRAICITY.md](docs/ALGEBRAICITY.md): exact torus
  counts, LLL exclusions, and what they add to Svoray's arXiv:2608.28332.
* **a_2(n) < κ^{n²} for large odd n:** [docs/ODD_LARGE_N.md](docs/ODD_LARGE_N.md),
  a computer-assisted proof that Svoray's exceptional set E_2 is finite.

## Build and run

```powershell
cargo build --release
# reproduce Baxter's 43 decimals (seconds)
.\target\release\hsq --limbs 6 --nmax 60 --grow 1.15
# ~100 decimals, 448-bit, about 11 minutes on a 12-core desktop
.\target\release\hsq --limbs 7 --nmax 830 --grow 1.08 --tol -125 --bound 1 --bound-min 700 --checkpoint runs\l7.ckpt --out runs\l7.csv
# continue from a checkpoint at higher precision: 120 decimals, about 45 min more
.\target\release\hsq --limbs 8 --resume runs\l7.ckpt --nstart 859 --nmax 1700 --grow 1.1 --tol -145 --bound 1 --bound-min 1400 --checkpoint runs\l8.ckpt --out runs\l8.csv
python -I scripts\analyze.py runs\l7.csv runs\l8.csv
# to 175 decimals on the GPU (build gpu\mpgemm.dll first with gpu\build.bat)
.\target\release\hsq --gpu 1 --limbs 11 --resume runs\l8.ckpt --sizes 2000,2400,2880,3460,4150,4980 --tol -230 --checkpoint runs\l11.ckpt --out runs\l11.csv
.\target\release\hsq --gpu 1 --limbs 12 --resume runs\l11.ckpt --sizes 4980,5980,7170,8300,10000 --tol -240 --checkpoint runs\l12.ckpt --out runs\l12.csv
```

Options: `--limbs L` sets 64·L-bit mantissas (0 = f64). `--sizes a,b,c` or
`--nstart/--nmax/--grow` set the truncation schedule (total n = n0 + n1).
`--tol` is the log10 global convergence floor, and `--margin` (default −3) sets
how far below the expected truncation error each size is converged. `--bound 1`
adds the Chan–Rechnitzer lower-bound estimator, `--bound-min` the smallest n
for it. `--checkpoint`/`--resume` save and load state; resuming may change
precision. `--gpu 1` offloads large GEMMs, the Householder
tridiagonalisation and the eigenvector back-transform to `gpu\mpgemm.dll`
(path overridable with `HSQ_GPU_DLL`). Without the DLL everything runs on the
CPU; the GPU and CPU paths gave identical κ in the cross-checks.
`--vumps 1` runs the VUMPS cross-check instead of CTMRG, with the same
`--limbs`, `--sizes`, `--tol`, `--margin`, `--gpu`, `--checkpoint` and
`--resume` options (`--kdim` sets the Krylov dimension, default 6).
`--rot 1` runs CTMRG on the 45°-rotated lattice (diagonal corners, z = 1
only), a check with a different truncation; it takes the same options. Its
step peaks at about 2 n² records (~21 GB at n = 10 000, 768-bit). Set
`HSQ_SPILL=path` to park F on disk during the eigen phase, and `HSQ_BLK` to set the
projection block size (default 1024). Pass an
explicit `--tol` (e.g. `--tol -145` at 512 bits) with any of these. Output is
CSV, one row per size: κ, digits agreeing with Baxter and
with Chan–Rechnitzer, the smallest kept and largest dropped CTM eigenvalue,
lower bound, and density. Stderr shows the time split per phase.

## Code

| file | contents |
|---|---|
| `src/mpf.rs` | `MpF<L>`: sign, i32 exponent, L×64-bit limbs; truncating add/mul (short product), Newton div/sqrt, decimal I/O; `MpAcc<L>` fused fixed-point dot-product accumulator |
| `src/linalg.rs` | tiled rayon GEMMs (GPU dispatch for large ones), packed symmetric storage, in-place Householder tridiagonalisation (CPU or GPU), rational QL eigenvalues, inverse-iteration vectors for the kept states, compact-WY back-transform |
| `src/gpu.rs`, `gpu/mpgemm.cu` | run-time-loaded CUDA kernels: multiprecision GEMM, tridiagonalisation matvec and rank-2 update (build with `gpu/build.bat`) |
| `src/ctmrg.rs` | hard-square CTMRG step (expand, diagonalise, keep the n largest across both sectors, project), eq. (24) κ estimator, density, checkpoints |
| `src/bound.rs` | Chan–Rechnitzer variational bound κ ≥ η/ξ by power iteration from the CTM fixed point |
| `src/vumps.rs` | VUMPS cross-check: variational uniform MPS for the row transfer matrix in the same spin-sector form, restarted Arnoldi eigensolvers, bond expansion, checkpoints |
| `src/ctmrg_rot.rs` | rotated-lattice CTMRG: odd sublattice summed out, Baxter CTM of the resulting 2-state IRF model on the even sublattice (corners bounded by diagonals of Z²), κ = √κ_face, checkpoints |
| `scripts/ctm_rot_proto.py` | f64 numpy prototype of the rotated-lattice CTMRG |
| `scripts/compare_rot.py`, `scripts/rot_extrap.py` | per-size comparison of rotated and axis CTMRG; the combination 2κ_R − κ_C (`scripts/test_rot_extrap.py` tests it) |
| `scripts/odd_large_n_exact.py` | exact rational/integer check of the two inequalities in ODD_LARGE_N.md §5 (standard library only) |
| `scripts/vumps_proto.py` | f64 numpy prototype of the VUMPS equations |
| `scripts/compare_vumps.py` | per-size comparison of VUMPS κ(χ) with CTMRG κ(n) and KAPPA.txt |
| `scripts/analyze.py` | convergence fits, error law, time/RAM/disk projections |
| `runs/` | CSV and logs of the runs quoted in RESULTS.md (checkpoints are git-ignored) |
| `KAPPA.txt` | κ to 175 decimals |

# Hard-square entropy constant κ

κ = lim (number of independent sets of the n×n grid)^(1/n²) = 1.50304808247533226432…

This repo is a Rust implementation of Baxter's corner-transfer-matrix method,
in the CTMRG form of Nishino–Okunishi and Chan–Rechnitzer, in fixed-width
multiprecision arithmetic. It extends κ from the 87 correct decimals in the
literature to **120 decimals** (about an hour on a 12-core desktop), and
models the cost of going further:

```
κ = 1.5030480824 7533226432 2066329475 5536893857 8103861030 5062028101
      7359338503 9692344038 0463299567 8567766101 9224727949 1496909103 …
```

These are well-converged numerical digits, not a rigorous enclosure; see
docs/RESULTS.md for the evidence.

* **Prior art:** [docs/LITERATURE.md](docs/LITERATURE.md). The record before
  this work was Chan & Rechnitzer 2014 (89-decimal lower bound, estimate good
  to 87), not Baxter's 43.
* **Results, convergence and cost model:** [docs/RESULTS.md](docs/RESULTS.md).
* **GPU port design:** [docs/GPU_PLAN.md](docs/GPU_PLAN.md).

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
```

Options: `--limbs L` sets 64·L-bit mantissas (0 = f64). `--sizes a,b,c` or
`--nstart/--nmax/--grow` set the truncation schedule (total n = n0 + n1).
`--tol` is the log10 global convergence floor, and `--margin` (default −3) sets
how far below the expected truncation error each size is converged. `--bound 1`
adds the Chan–Rechnitzer lower-bound estimator, `--bound-min` the smallest n
for it. `--checkpoint`/`--resume` save and load state; resuming may change
precision. `--eig ql` selects the original full-QL eigensolver (default
`split`). Output is CSV, one row per size: κ, digits agreeing with Baxter and
with Chan–Rechnitzer, the smallest kept and largest dropped CTM eigenvalue,
lower bound, and density. Stderr shows the time split per phase.

## Code

| file | contents |
|---|---|
| `src/mpf.rs` | `MpF<L>`: sign, i64 exponent, L×64-bit limbs; truncating add/mul (short product), Newton div/sqrt, decimal I/O |
| `src/linalg.rs` | dense matrices, rayon matmul, symmetric eigensolvers: Householder tred2 + implicit QL (full vectors), and a split version (QL eigenvalues + inverse-iteration vectors for the kept states + one GEMM back-transform) |
| `src/ctmrg.rs` | hard-square CTMRG step (expand, diagonalise, keep the n largest across both sectors, project), eq. (24) κ estimator, density, checkpoints |
| `src/bound.rs` | Chan–Rechnitzer variational bound κ ≥ η/ξ by power iteration from the CTM fixed point |
| `scripts/analyze.py` | convergence fits, error law, time/RAM/disk projections |
| `runs/` | CSV and logs of the runs quoted in RESULTS.md (checkpoints are git-ignored) |
| `KAPPA.txt` | κ to 120 decimals |

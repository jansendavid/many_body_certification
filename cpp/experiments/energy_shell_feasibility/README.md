# Energy-shell feasibility

This experiment asks whether a periodic quantum-spin Hamiltonian can have a
stationary state supported in an energy interval `[E_low,E_up]`.  It uses the
existing translation-reduced Pauli moments and momentum/sign blocks.

For a main moment basis `B_M` and independently configurable shell basis
`B_L`, the relaxation imposes

```text
M_ab = <X_a^dagger X_b>                         >= 0
K_ab = <X_a^dagger X_b H>
L_low = K - E_low M_L                           >= 0
L_up  = E_up M_L - K                            >= 0
< [H,O] > = 0                                   (configurable)
<1> = 1
```

The right insertion is the moment consequence of
`(H-E_low)rho >= 0`, `(E_up-H)rho >= 0`, and `[rho,H]=0`. A middle
insertion `<X_a^dagger H X_b>` would only be valid as a ground-state
optimality condition and can incorrectly exclude exact excited eigenstates.

All products use the repository's existing Pauli normal form, complex phase,
translation canonicalization, variable map, and realified momentum blocks.
`K` is computed once and reused for both localizing matrices. The default
objective is the constant zero. As in the ordinary moment construction, the
identity is included implicitly in the zero-momentum symmetry-even shell
block.

At the exact density-matrix level these constraints are equivalent to the
existence of a stationary state supported in the shell. At finite moment
level they are only a relaxation:

- `certified_empty`: MOSEK returned trustworthy primal infeasibility. The
  shell is rigorously certified to contain no eigenvalue, assuming the
  relaxation was constructed correctly and the numerical certificate is
  reliable.
- `feasible_inconclusive`: the finite relaxation is feasible. This does not
  prove that the shell contains an eigenvalue.
- `numerical_unknown`: no reliable conclusion; solver failures and ambiguous
  statuses are never reported as empty-shell certificates.

## Build and test

Set `MOSEK` and `EIGEN`, then run:

```sh
make -C experiments/energy_shell_feasibility all
make -C experiments/energy_shell_feasibility test
```

On macOS, set `DYLD_LIBRARY_PATH="$MOSEK/bin"` when launching a binary if the
Fusion dynamic library is not found through its install name.

## Examples

From `many_body_certification/cpp`:

```sh
DYLD_LIBRARY_PATH="$MOSEK/bin" bin/run_energy_shell \
  --model tfi1d --dimension 1 --L 4 --boundary periodic \
  --E-low -2 --E-up -1 --moment-level 2 --shell-level 1 \
  --stationarity-level basis --J -1 --field -0.7

DYLD_LIBRARY_PATH="$MOSEK/bin" bin/run_energy_shell \
  --model xxz2d --dimension 2 --Lx 2 --Ly 2 --boundary periodic \
  --E-low -2 --E-up -1 --moment-level 2 --shell-level 1 \
  --stationarity-level basis --J 1 --Delta 1
```

`--stationarity-level` accepts `none`, `basis` (default), or `pairwise`.
Incomplete stationarity constraints weaken the relaxation. `--moment-level`
sets `B_M`; `--shell-level` independently selects the degree-filtered `B_L`
and must not exceed the moment level.

Other options are `--model`, `--dimension`, `--L`, `--Lx`, `--Ly`,
`--boundary`, `--E-low`, `--E-up`, `--symmetry-sector`, `--output`,
`--solver-tolerance`, `--verbose`, and `--no-block-diagonalization`.
`--no-block-diagonalization` disables the compatible internal sign/axis
operator-sector reduction for diagnostics while retaining translation
momentum blocks.

Only periodic boundaries are supported by the current lattice implementation.
Physical Hilbert-space sector
selection is intentionally rejected; the existing operator-space symmetry
and momentum block diagonalization is distinct from such a restriction.

## Spectrum scans

Fixed-width windows:

```sh
DYLD_LIBRARY_PATH="$MOSEK/bin" bin/scan_energy_shell \
  --model tfi1d --L 4 --moment-level 2 --shell-level 1 \
  --stationarity-level basis --E-start -5 --E-stop 5 --delta 0.25 \
  --output experiments/energy_shell_feasibility/results/tfi_scan.csv
```

User-provided intervals contain whitespace-separated `E_low E_up` pairs:

```sh
DYLD_LIBRARY_PATH="$MOSEK/bin" bin/scan_energy_shell \
  --model xxz2d --Lx 2 --Ly 2 --moment-level 2 --shell-level 1 \
  --intervals experiments/energy_shell_feasibility/configs/intervals.txt
```

Each CSV row reports the interval, raw solver status, three-way
interpretation, runtime, scalar moment count, ordinary/lower/upper block
sizes, stationarity-constraint count, and available primal/dual residuals.
Generated results are ignored.

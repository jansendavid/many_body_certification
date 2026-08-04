#!/bin/sh
set -eu

experiment_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cpp_dir=$(CDPATH= cd -- "$experiment_dir/../.." && pwd)

make -C "$experiment_dir" all
DYLD_LIBRARY_PATH="$MOSEK/bin" "$cpp_dir/bin/run_energy_shell" \
  $(tr '\n' ' ' < "$experiment_dir/configs/tfi_1d.args")
DYLD_LIBRARY_PATH="$MOSEK/bin" "$cpp_dir/bin/run_energy_shell" \
  $(tr '\n' ' ' < "$experiment_dir/configs/xxz_2d.args")

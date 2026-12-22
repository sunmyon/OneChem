#!/bin/sh
# Use separate build trees for the two Newton residual gates.
set -eu
cd "$(dirname "$0")/../.."
flags=$(cat tests/replay/arepo_chemistry_flags.txt)
build() {
  dir=$1
  echo "== building $2 ($3)"
  make -s BUILDDIR="$dir" EXEC="$2" EXTRA_OPT="$flags $3" >"$dir.log" 2>&1 || {
    echo "Build failed, see $PWD/$dir.log" >&2
    exit 2
  }
}
build build-replay 1ZONE_replay ""
build build-replay-gate1 1ZONE_replay_gate1 "-DCHEMISTRY_NEWTON_RESIDUAL_GATE_LIMIT=1.0"
exec python3 tests/replay/check_energy_replay.py

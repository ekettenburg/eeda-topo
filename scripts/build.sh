#!/usr/bin/env bash
# Build the bench: build/bench
set -euo pipefail
. "$(dirname "$0")/env.sh"
cd "$ROOT"
"$CMM_GUI/tools/cmmgui" build Bench.cmm -o build/bench

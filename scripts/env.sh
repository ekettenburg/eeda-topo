# Sourced by the other scripts: where the pieces are.
#   EEDA_CORE   the eeda checkout (model, KiCad reader, DRC, ...) -- default: ../cmm-eda, linked as ./core
#   CMM_GUI     the cmm-gui checkout (compiler driver + native layer) -- default: ../cmm-gui
#   ./router    the eeda-router submodule (A* router, scoring, boards' baselines)
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export EEDA_TOPO_ROOT="$ROOT"
export CMM_GUI="${CMM_GUI:-$ROOT/../cmm-gui}"
CORE_DIR="${EEDA_CORE:-$ROOT/../cmm-eda}"
if [ ! -d "$CORE_DIR" ]; then
  echo "eeda core not found at $CORE_DIR (set EEDA_CORE, or clone ekettenburg/cmm-eda next to this repo)" >&2; return 1 2>/dev/null || exit 1
fi
if [ ! -f "$ROOT/router/src/AutoRoute.cmm" ]; then
  echo "router submodule missing: git submodule update --init router" >&2; return 1 2>/dev/null || exit 1
fi
[ -e "$ROOT/core" ] || ln -sfn "$CORE_DIR" "$ROOT/core"
export CMMGUI_PATH="$ROOT/src:$ROOT/router/src:$ROOT/core${CMMGUI_PATH:+:$CMMGUI_PATH}"
mkdir -p "$ROOT/build"

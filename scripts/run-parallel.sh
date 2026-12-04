#!/usr/bin/env bash
# All boards on all cores (same script as eeda-router's, run with this repository's build): see router/scripts/run-parallel.sh -h
HERE="$(cd "$(dirname "$0")" && pwd)"
export EEDA_ENV="$HERE/env.sh"
exec "$HERE/../router/scripts/run-parallel.sh" "$@"

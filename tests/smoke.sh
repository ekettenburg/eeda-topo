#!/usr/bin/env bash
# Smoke test (router/tests/smoke.sh with this repository's build): pic-programmer in every mode.
HERE="$(cd "$(dirname "$0")" && pwd)"
export EEDA_ENV="$HERE/../scripts/env.sh"
exec "$HERE/../router/tests/smoke.sh" "$@"

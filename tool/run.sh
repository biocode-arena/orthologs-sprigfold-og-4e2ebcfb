#!/usr/bin/env bash
set -eu
dir="$(cd "$(dirname "$0")" && pwd)"
if [[ ! -x "$dir/sprig" ]]; then "$dir/build.sh"; fi
exec "$dir/sprig" "$@"

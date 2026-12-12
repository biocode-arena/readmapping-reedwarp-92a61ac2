#!/bin/sh
set -eu
base=$(dirname "$0")
[ -x "$base/reedwarp" ] || "$base/build.sh"
exec "$base/reedwarp" "$@"

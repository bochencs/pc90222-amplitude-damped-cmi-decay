#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="${TMPDIR:-/tmp}"
LEAN_PATH="${LEAN_PATH:-}"
if [ -n "${MATHLIB_CACHE:-}" ] && [ -d "$MATHLIB_CACHE" ]; then
  [ -d "$MATHLIB_CACHE/build/lib/lean" ] && LEAN_PATH="$MATHLIB_CACHE/build/lib/lean"
  for dir in "$MATHLIB_CACHE"/packages/*/.lake/build/lib/lean; do
    [ -d "$dir" ] && LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$dir"
  done
elif [ -d ".lake/packages" ]; then
  [ -d ".lake/build/lib/lean" ] && LEAN_PATH=".lake/build/lib/lean"
  for dir in .lake/packages/*/.lake/build/lib/lean; do
    [ -d "$dir" ] && LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$dir"
  done
fi
export LEAN_PATH
lean="${LEAN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.35.0/bin/lean}"
if [ ! -x "$lean" ]; then
  lean="$(command -v lean)"
fi
"$lean" --version
"$lean" -j1 -DwarningAsError=true "${1:-PC90222.lean}"

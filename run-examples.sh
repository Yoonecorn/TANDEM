#!/bin/sh
# SPDX-License-Identifier: MIT OR Apache-2.0
set -eu
base=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd -P)
cd "$base"
if [ "$(uname -s):$(uname -m)" != Darwin:arm64 ]; then
  printf '%s\n' "Use the native Terminal on an Apple Silicon Mac." >&2
  exit 1
fi
target=aarch64-apple-darwin
state="$base/.tandem/$target"
[ -f "$state/READY" ] || { printf '%s\n' "Run ./install.sh first." >&2; exit 1; }
export TANDEM_BIN_DIR="$state/build/$target/release"
python="$state/venv/bin/python"
if [ "$#" -gt 1 ]; then
  printf '%s\n' "Usage: ./run-examples.sh [new-output-folder]" >&2
  exit 2
fi
if [ "$#" -eq 1 ]; then
  mkdir "$1"
  output=$(CDPATH='' cd "$1" && pwd -P)
else
  output=$(mktemp -d "${TMPDIR:-/tmp}/tandem-examples.XXXXXXXX")
fi
for example in 01-observed 02-native-removal 03-both-methods; do
  "$python" -B scripts/run_example.py "examples/$example" "$output/$example"
  "$python" -B scripts/verify_report.py "$output/$example/report"
done
printf '%s\n' "Examples and verified reports: $output"

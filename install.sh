#!/bin/sh
# SPDX-License-Identifier: MIT OR Apache-2.0
# Local installation from a TANDEM Git checkout.
set -eu
umask 022

fail() { printf '%s\n' "TANDEM install: $*" >&2; exit 1; }
base=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd -P)
cd "$base"
[ "$(uname -s):$(uname -m)" = Darwin:arm64 ] ||
  fail "Use the native Terminal on an Apple Silicon Mac. See docs/INSTALL-AND-EXAMPLES.md."
machine=arm64
rust_target=aarch64-apple-darwin
for tool in git cargo rustc curl shasum make tar; do
  command -v "$tool" >/dev/null || fail "Missing $tool. See docs/INSTALL-AND-EXAMPLES.md."
done
git rev-parse --verify HEAD >/dev/null 2>&1 || fail "Clone the TANDEM Git repository and run this from the checkout."
if ! /usr/bin/xcrun --sdk macosx --find clang >/dev/null 2>&1; then
  fail "Xcode Command Line Tools are unavailable in this architecture. Install or select a compatible Xcode/CLT, then retry in a native Terminal."
fi
[ "$(rustc -vV | sed -n 's/^host: //p')" = "$rust_target" ] ||
  fail "Rust must target $rust_target from this shell. Choose a matching native Rust toolchain."
python=${TANDEM_PYTHON:-python3.11}
if [ -z "${TANDEM_PYTHON:-}" ] && ! command -v "$python" >/dev/null; then
  python=/usr/bin/python3
fi
if ! "$python" -c 'import platform, sys; sys.exit(not (platform.python_implementation() == "CPython" and sys.version_info[:2] in [(3,9),(3,11)] and platform.machine() == sys.argv[1]))' "$machine"; then
  fail "Set TANDEM_PYTHON to native $machine CPython 3.11 or 3.9."
fi

state="$base/.tandem/$rust_target"
mkdir -p "$state/logs"
lock="$state/.install-lock"
mkdir "$lock" 2>/dev/null || fail "Another install is running or a previous one was interrupted. Remove $lock only after checking the process."
work=''
cleanup() {
  if [ -n "$work" ]; then rm -rf "$work"; fi
  rmdir "$lock"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
icu="$state/icu-78.1"
sha=6217f58ca39b23127605cfc6c7e0d3475fe4b0d63157011383d716cb41617886
if [ ! -f "$icu/SHA256SUMS" ] || ! (cd "$icu" && shasum -a 256 -c SHA256SUMS >/dev/null); then
  work=$(mktemp -d /private/tmp/tandem-icu.XXXXXXXX)
  tgz="$work/icu4c-78.1-sources.tgz"
  if [ -n "${TANDEM_ICU_ARCHIVE:-}" ]; then
    cp "$TANDEM_ICU_ARCHIVE" "$tgz" || fail "Could not read TANDEM_ICU_ARCHIVE."
  else
    curl -fLSs --retry 2 --max-time 240       https://github.com/unicode-org/icu/releases/download/release-78.1/icu4c-78.1-sources.tgz       -o "$tgz" || fail "ICU4C download failed. Retry or supply the official archive with TANDEM_ICU_ARCHIVE."
  fi
  printf '%s  %s\n' "$sha" "$tgz" | shasum -a 256 -c >/dev/null ||
    fail "ICU4C source checksum mismatch."
  tar -xzf "$tgz" -C "$work"
  mkdir "$work/build"
  jobs=$(/usr/sbin/sysctl -n hw.logicalcpu 2>/dev/null || printf '4')
  case "$jobs" in ''|*[!0-9]*) jobs=4;; esac
  [ "$jobs" -le 8 ] || jobs=8
  if ! (cd "$work/build" && env -u ICU_DATA ../icu/source/runConfigureICU MacOSX       --enable-static --disable-shared --with-data-packaging=static       --disable-tests --disable-samples --prefix="$work/prefix" &&
      make -j "$jobs" && make install) >"$state/logs/icu-build.log" 2>&1; then
    fail "Private ICU4C build failed. See $state/logs/icu-build.log."
  fi
  mkdir -p "$icu/lib"
  for lib in libicui18n.a libicuuc.a libicudata.a; do
    cp "$work/prefix/lib/$lib" "$icu/lib/$lib"
  done
  (cd "$icu" && shasum -a 256 lib/libicui18n.a lib/libicuuc.a lib/libicudata.a > SHA256SUMS)
fi

venv="$state/venv"
"$python" -m venv "$venv" >"$state/logs/python.log" 2>&1 ||
  fail "Could not create the project virtual environment. See $state/logs/python.log."
set -- --index-url https://pypi.org/simple
if [ -n "${TANDEM_WHEELHOUSE:-}" ]; then
  set -- --no-index --find-links "$TANDEM_WHEELHOUSE"
fi
if ! "$venv/bin/python" -m pip --isolated --disable-pip-version-check --no-cache-dir install \
     "$@" --only-binary=:all: --no-deps --require-hashes -r requirements.txt >>"$state/logs/python.log" 2>&1; then
  fail "Pinned rpds-py installation failed. See $state/logs/python.log or supply a verified wheelhouse."
fi
export CARGO_HOME=${TANDEM_CARGO_HOME:-"$state/cargo"}
export CARGO_TARGET_DIR="$state/build"
export TANDEM_ICU_LIB_DIR="$icu/lib"
if [ "${TANDEM_OFFLINE:-0}" != 1 ]; then
  cargo fetch --locked --target "$rust_target" >"$state/logs/cargo-fetch.log" 2>&1 ||
    fail "Cargo fetch failed. See $state/logs/cargo-fetch.log."
fi
cargo build --locked --offline --release --workspace --target "$rust_target" >"$state/logs/cargo-build.log" 2>&1 ||
  fail "The executable build failed. See $state/logs/cargo-build.log."
printf '%s\n' "$rust_target" >"$state/READY"
printf '%s\n' "Installed in $state. Run ./run-examples.sh."

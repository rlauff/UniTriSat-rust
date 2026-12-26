#!/usr/bin/env bash
# Builds the browser version from a checkout of this repository:
#   web/build-web.sh [OUTPUT-DIR]      (default: web/dist)
# writes unitrisat.js, unitrisat.wasm, worker.js and LICENSES.txt.
# Needs rustup, git, python3, make, m4 and a C compiler. The pinned
# Emscripten SDK goes to $EMSDK_DIR (default ~/.cache/emsdk, about 1.6 GB).
set -euo pipefail

EMSDK_VERSION=6.0.2 # of the time of the pinned Rust release: std and emcc must agree
EMSDK_COMMIT=ca38f487f28b7c3c16f8f70cd0e012099ac4b7e2
TARGET=wasm32-unknown-emscripten
JOBS=${JOBS:-8}

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
if [ ! -f "$root/web/worker.js" ] || [ ! -f "$root/Cargo.toml" ]; then
  echo "run this script as web/build-web.sh in a checkout of the repository" >&2
  exit 1
fi
mkdir -p "${1:-$root/web/dist}"
out=$(cd "${1:-$root/web/dist}" && pwd)
target_dir=${CARGO_TARGET_DIR:-$root/target}
work=$target_dir/web
emsdk=${EMSDK_DIR:-$HOME/.cache/emsdk}
cd "$root"

# 1. Emscripten and the Rust target.
if [ ! -d "$emsdk/.git" ]; then
  git clone --quiet https://github.com/emscripten-core/emsdk.git "$emsdk"
fi
if [ "$(git -C "$emsdk" rev-parse HEAD)" != "$EMSDK_COMMIT" ]; then
  git -C "$emsdk" cat-file -e "$EMSDK_COMMIT" 2>/dev/null || git -C "$emsdk" fetch --quiet origin
  git -C "$emsdk" checkout --quiet "$EMSDK_COMMIT"
fi
"$emsdk/emsdk" install "$EMSDK_VERSION" # skips what is there
"$emsdk/emsdk" activate "$EMSDK_VERSION" >/dev/null
# shellcheck disable=SC1091
EMSDK_QUIET=1 source "$emsdk/emsdk_env.sh"
rustup target add "$TARGET"

# No path of this machine in the files: the home directory (with the cargo
# registry and the SDK, if they are in it), the cargo home and the checkout.
cargo_home=${CARGO_HOME:-$HOME/.cargo}
maps="-ffile-prefix-map=$HOME=/home -ffile-prefix-map=$cargo_home=/cargo -ffile-prefix-map=$emsdk=/emsdk -ffile-prefix-map=$root=/unitrisat"
remaps="--remap-path-prefix=$HOME=/home --remap-path-prefix=$cargo_home=/cargo --remap-path-prefix=$emsdk=/emsdk --remap-path-prefix=$root=/unitrisat"

# 2. GMP, from the source in the gmp-mpfr-sys crate (checksum in Cargo.lock):
# its own build does not know this target, but it takes a finished library
# from its cache. Plain C with 32-bit limbs.
cargo fetch --locked --target "$TARGET"
read -r gmp_version gmp_crate < <(cargo metadata --locked --format-version 1 | python3 -I -c '
import json, os, sys
for package in json.load(sys.stdin)["packages"]:
    if package["name"] == "gmp-mpfr-sys":
        print(package["version"], os.path.dirname(package["manifest_path"]))')
cache=$work/gmp-cache/${gmp_version%.*}/$TARGET/$gmp_version
if [ ! -f "$cache/libgmp.a" ] || [ web/gmp-wasm32.h -nt "$cache/libgmp.a" ]; then
  rm -rf "$work/gmp"
  mkdir -p "$work/gmp" "$cache"
  source_dir=$(echo "$gmp_crate"/gmp-*-c)
  cp web/gmp-wasm32.h "$work/gmp/"
  (
    cd "$work/gmp"
    CC_FOR_BUILD=cc emconfigure "$source_dir/configure" --host=none \
      --disable-assembly --disable-shared \
      CFLAGS="-O3 $maps -include $work/gmp/gmp-wasm32.h"
    emmake make -j"$JOBS"
  ) >"$work/gmp.log" 2>&1 || { tail -30 "$work/gmp.log"; exit 1; }
  cp "$work/gmp/gmp.h" "$work/gmp/.libs/libgmp.a" "$cache/"
fi
export GMP_MPFR_SYS_CACHE=$work/gmp-cache

# 3. The program. Rust's std uses WebAssembly exceptions, so C++ must too.
export CFLAGS_wasm32_unknown_emscripten="-fwasm-exceptions $maps"
export CXXFLAGS_wasm32_unknown_emscripten="-fwasm-exceptions $maps"
flags=(
  -sMODULARIZE=1 -sEXPORT_NAME=createUnitrisat -sENVIRONMENT=worker,node
  -sINVOKE_RUN=0 -sEXIT_RUNTIME=1 -sFORCE_FILESYSTEM=1
  -sEXPORTED_RUNTIME_METHODS=callMain,FS
  -sALLOW_MEMORY_GROWTH=1 -sINITIAL_MEMORY=64MB -sMAXIMUM_MEMORY=4GB
  -sSTACK_SIZE=16MB -sGROWABLE_ARRAYBUFFERS=0
)
rustflags=$remaps
for flag in "${flags[@]}"; do rustflags+=" -Clink-arg=$flag"; done
CARGO_TARGET_WASM32_UNKNOWN_EMSCRIPTEN_RUSTFLAGS=$rustflags \
CARGO_PROFILE_RELEASE_LTO=fat \
CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 \
CARGO_PROFILE_RELEASE_STRIP=true \
  cargo build --locked --release --jobs "$JOBS" --target "$TARGET" \
    --package unitrisat-cli --bin unitrisat

# 4. The files of the page.
built=$target_dir/$TARGET/release
install -m 644 "$built/unitrisat.js" "$built/unitrisat.wasm" \
  web/worker.js web/LICENSES.txt "$out/"
ls -l "$out"

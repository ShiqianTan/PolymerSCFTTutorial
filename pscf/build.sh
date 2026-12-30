#!/usr/bin/env bash
# Build pinned legacy PSCF privately. Does not install globally.
set -euo pipefail
base=${1:-output/pscf-env}
mkdir -p "$base"
base=$(cd "$base" && pwd)
fetch_commit() {
    local repo=$1 rev=$2 target=$3
    if [ ! -d "$target/.git" ]; then
        git clone --no-checkout "https://github.com/dmorse/$repo.git" "$target"
        git -C "$target" checkout --detach "$rev"
    fi
    if [ "$(git -C "$target" rev-parse HEAD)" != "$rev" ]; then
        echo "Unexpected revision in $target. Choose another build directory." >&2
        exit 1
    fi
}
fetch_commit pscf b84e0c9b609d7550863b66657d0f481d5ecd30e5 "$base/pscf"
fetch_commit pscf-examples a67286bb2a839755980552b0188553c5d4bb0d02 "$base/pscf-examples"
cd "$base/pscf/make"
if [ ! -f config.mk ]; then cp config.mk_r config.mk; fi
libdirs=""
if [ -n "${FFTW_PREFIX:-}" ]; then
    libdirs="-L$FFTW_PREFIX/lib"
elif [ "$(uname -s)" = Darwin ]; then
    libdirs="-L$(brew --prefix fftw)/lib"
fi
make -j4 pscf LIBDIRS="$libdirs" FORPEDO="python3 ../tools/python/preprocess-0.6.1/preprocess.py"
printf 'PSCF executable: %s\n' "$base/pscf/make/pscf"

#!/usr/bin/env bash
# CPU-only, out-of-source build. No global installation.
set -euo pipefail
root=${1:-output/pscfpp}
rev=4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3
if [[ ! -d "$root/.git" ]]; then
    git clone --no-checkout https://github.com/dmorse/pscfpp.git "$root"
    git -C "$root" checkout --detach "$rev"
fi
cd "$root"
[[ $(git rev-parse HEAD) == "$rev" ]] || { echo "Wrong revision, use a fresh directory" >&2; exit 1; }
git submodule update --init --recursive
git submodule status
export PYTHONPATH="$PWD/lib/python${PYTHONPATH:+:$PYTHONPATH}"
if [[ ! -f bld/config.mk ]]; then ./configure; fi
grep -Fxq "ROOT_DIR=$PWD" bld/config.mk || { echo "Moved tree: rerun ./configure" >&2; exit 1; }
options=("PSCF_CPP=1" "PSCF_CUDA=")
if [[ -n "${GSL_PREFIX:-}" ]]; then
    options+=("GSL_INC=-I$GSL_PREFIX/include")
    if [[ -f "$GSL_PREFIX/lib/libgsl.a" && -f "$GSL_PREFIX/lib/libgslcblas.a" ]]; then
        options+=("GSL_LIB=$GSL_PREFIX/lib/libgsl.a $GSL_PREFIX/lib/libgslcblas.a")
    else
        options+=("GSL_LIB=-L$GSL_PREFIX/lib -lgsl -lgslcblas -lm")
    fi
elif grep -q '^GSL_LIB=GSL_LIB_AUTO' bld/config.mk; then
    echo "Set GSL_PREFIX or install GSL and rerun ./configure" >&2
    exit 1
fi
if [[ -n "${FFTW_PREFIX:-}" ]]; then
    options+=("FFTW_INC=-I$FFTW_PREFIX/include" "FFTW_LIB=-L$FFTW_PREFIX/lib -lfftw3")
fi
for target in pscf_1d pscf_rp; do
    make -j"${JOBS:-4}" "$target" "${options[@]}"
done
ls -l bin/pscf_1d bin/pscf_rpc

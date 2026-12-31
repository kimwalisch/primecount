#!/bin/bash
# Build the three sieve variants from committed sources in a new directory.
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: bash prepare.sh NEW_DIRECTORY [CPU_FLAG]" >&2
    exit 2
fi

review=$(cd "$(dirname "$0")" && pwd -P)
repo=$(dirname "$review")
master=d0635d51c86bfa72704fea726670a76e079189f7
head=69e47abc07f50f8dd161544a35a09ad9f8bea612
flags="-Wall -Wextra -pedantic -Werror ${2:-}"
export CC=${CC:-cc}
export CXX=${CXX:-c++}

if [[ $(uname -s) == Darwin && $(uname -m) != arm64 ]]; then
    echo "Use a native arm64 shell for the Apple Silicon measurements." >&2
    exit 1
fi

mkdir "$1"
work=$(cd "$1" && pwd -P)
{
    echo "master $master"
    echo "head $head"
    echo "shared $head plus shared-wheel.patch"
    echo "flags $flags"
    uname -smr
    if [[ $(uname -s) == Darwin ]]; then
        sw_vers
        sysctl hw.ncpu hw.model
        sysctl machdep.cpu.brand_string || true
    fi
    "$CC" --version
    "$CXX" --version
    cmake --version
} | tee "$work/environment.txt"

mkdir "$work/master" "$work/head"
git -C "$repo" archive "$master" | tar -xf - -C "$work/master"
git -C "$repo" archive "$head" | tar -xf - -C "$work/head"
cp -R "$work/head" "$work/shared"
cp "$review/shared-wheel.patch" "$work/"
(
    cd "$work/shared"
    # Keep git apply inside the exported tree even for builds under the checkout.
    export GIT_CEILING_DIRECTORIES="$work"
    git apply --check ../shared-wheel.patch
    git apply ../shared-wheel.patch
    grep -q 'CrossOff::COUNT_SMALL' src/sieve/Sieve.cpp
)

for variant in master head shared; do
    src="$work/$variant"
    build="$work/build-$variant"
    echo "Building and testing $variant. See $work/$variant.log"
    (
        cmake -S "$src" -B "$build" -G "Unix Makefiles" \
            -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON \
            -DCMAKE_C_FLAGS="$flags" -DCMAKE_CXX_FLAGS="$flags"
        cmake --build "$build" --parallel "${JOBS:-8}"
        cd "$build"
        ctest --output-on-failure
        ./primecount --test
        ./primecount 1e18 -s | tee pi-1e18.log
        grep -qx '24739954287740860' pi-1e18.log
        file ./primecount
        if [[ $(uname -s) == Darwin ]]; then
            lipo ./primecount -verify_arch arm64
        fi

        # This independent test inspects private counters and wheel state.
        "$CXX" -std=c++14 -O2 -DENABLE_ASSERT -fno-access-control ${2:+"$2"} \
            -I"$src/include" -I"$src/src" -I"$src/lib/primesieve/include" \
            "$review/check.cpp" "$src/src/sieve/Sieve.cpp" \
            "$src/src/sieve/pre_sieve.cpp" -o check
        ./check
    ) > "$work/$variant.log" 2>&1
    tail -n 4 "$work/$variant.log"
done
echo "All three builds passed."

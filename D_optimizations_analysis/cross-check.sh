set -eu
cd "$(dirname "$0")"
compile() {
  tree=$1
  shift
  "$@" -std=c++14 -Wall -Wextra -pedantic -Werror -O3 -DNDEBUG -I"$tree/include" -I"$tree/src" -I"$tree/lib/primesieve/include" -c "$tree/src/gourdon/D.cpp" -o "$tree-D.o"
}
compile neonpm aarch64-linux-gnu-g++-16 -march=armv8-a
aarch64-linux-gnu-nm -C neonpm-D.o | grep 'D_pm_arm_neon<' | head -1
compile avx512pm g++-16 -march=icelake-server
nm -C avx512pm-D.o | grep 'D_pm_avx512<' | head -1

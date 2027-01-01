set -eu
cd "$(dirname "$0")"
rev=$1
comp=$2
case "$comp" in gcc) cc=gcc-16; cxx=g++-16;; clang) cc=clang-22; cxx=clang++-22;; esac
b="$rev-$comp"
case ${3:-} in
  native) b="$rev-native-$comp"; opt=-march=native; multi=ON;;
  scalar) b="$rev-scalar-$comp"; opt=-mpopcnt; multi=OFF;;
  *) opt=''; multi=ON;;
esac
CC=$cc CXX=$cxx cmake -G Ninja -B "$b" -S "$rev" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -pedantic -Werror $opt" -DCMAKE_C_FLAGS="-Wall -Wextra -pedantic -Werror $opt" -DBUILD_TESTS=ON -DBUILD_SHARED_LIBS=OFF -DWITH_MULTIARCH=$multi >"$b.build-log" 2>&1
cmake --build "$b" --parallel 14 >> "$b.build-log" 2>&1
echo done "$b"

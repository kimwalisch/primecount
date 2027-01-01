set -eu
d=$(dirname "$0")
rev=$1
comp=$2
case $comp in gcc) cc=gcc-16; cxx=g++-16;; clang) cc=clang-22; cxx=clang++-22;; esac
b="$d/$rev-$comp"
if [ "${3:-}" = native ]; then b=$b-native; opt=-march=native; else opt=; fi
CC=$cc CXX=$cxx cmake -G Ninja -B "$b" -S "$d/$rev" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-Wall -Wextra -pedantic -Werror $opt" -DCMAKE_C_FLAGS="-Wall -Wextra -pedantic -Werror $opt" -DBUILD_TESTS=ON -DBUILD_SHARED_LIBS=OFF >"$b.build-log" 2>&1
cmake --build "$b" --parallel 14 >> "$b.build-log" 2>&1
echo done "$b"

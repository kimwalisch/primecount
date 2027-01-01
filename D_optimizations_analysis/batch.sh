set -eu
cd "$(dirname "$0")"
for name in "$@"; do
  for c in gcc clang; do echo "$name $c"; done
done | xargs -P 7 -n 2 bash ./build.sh

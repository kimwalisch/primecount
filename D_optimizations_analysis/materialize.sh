#!/usr/bin/env bash
# Run in a fresh directory outside any worktree. Only reads the input repo.
set -eu
pkg=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$1" && pwd)
shift
revision=248749d100dfec32933668876162ddae8e28339c
if [ "$PWD" = "$pkg" ] || [ -e base ]; then
  echo 'Choose an empty experiment directory' >&2
  exit 1
fi
mkdir base
git -C "$repo" archive -o "$PWD/snapshot.tar" "$revision"
tar -xf snapshot.tar -C base
cp "$pkg"/*.py "$pkg"/*.sh "$pkg"/metrics.txt .
for name in "$@"; do
  case "$name" in
    final) patch="$pkg/recommended.patch" ;;
    *) patch="$pkg/patches/$name.patch" ;;
  esac
  test -f "$patch"
  mkdir "$name"
  tar -xf snapshot.tar -C "$name"
  (cd "$name" && git apply --no-index "$patch")
done

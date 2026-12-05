#!/usr/bin/env bash
# SPDX-License-Identifier: LGPL-2.1-or-later
#
# fetch-golden.sh DEST TEST...
#
# Copies each TEST's golden capture (test-stdout.log and its result files)
# from the oracle host into DEST/TEST/golden, but only after every check
# below passes for that test. Use it for every golden copy, never a bare
# tar or scp. A test that fails a check is skipped, with a message, and the
# script exits non-zero.
#
# 1. TEST is a ctest name in ctest-nonquick.txt or ctest-quick.txt (next to
#    this script). Its source directory is that entry's TEST_SOURCE: a
#    parallel `_npN` test shares the directory of its serial test.
# 2. That source directory is in the lane tree's manifest. Sealed tests are
#    removed from the lane tree.
# 3. Neither TEST nor its source directory's name occurs in the seal list.
#    The host checks this with `grep -q`, so nothing from the list is
#    printed.
#
# Environment: ORACLE_HOST (ssh target), ORACLE_DATA (the oracle data
# directory on that host), GOLDEN_SET (the determinism capture set,
# default nonquick-a).
set -u

here=$(cd "$(dirname "$0")" && pwd)
host=${ORACLE_HOST:?set ORACLE_HOST}
data=${ORACLE_DATA:?set ORACLE_DATA}
set_name=${GOLDEN_SET:-nonquick-a}
[ $# -ge 2 ] || { echo "usage: $0 DEST TEST..." >&2; exit 2; }
dest=$1
shift

# The TEST_SOURCE of ctest name $1, from the ctest listings, or nothing.
source_of() {
  local name=$1 f n
  for f in "$here/ctest-nonquick.txt" "$here/ctest-quick.txt"; do
    [ -f "$f" ] || continue
    n=$(grep -E "^ *Test +#[0-9]+: $name\$" "$f" | head -1 | sed -E 's/^ *Test +#([0-9]+):.*/\1/')
    [ -n "$n" ] || continue
    grep -E "^$n: Test command:" "$f" | head -1 | sed -nE 's/.*"-DTEST_SOURCE=([^"]+)".*/\1/p'
    return
  done
}

status=0
for t in "$@"; do
  src=$(source_of "$t")
  if [ -z "$src" ]; then
    echo "refused $t: not a ctest name in the listings" >&2
    status=1
    continue
  fi
  rel=${src#*/heldout/lane-tree/}
  if [ "$rel" = "$src" ]; then
    echo "refused $t: its source $src is not in the lane tree" >&2
    status=1
    continue
  fi
  # The checks and the copy run on the host in one call: the copy happens
  # only if both checks pass there.
  ssh -o ConnectTimeout=60 "$host" bash -s -- "$data" "$set_name" "$t" "$rel" < <(cat <<'REMOTE'
set -u
data=$1; set_name=$2; t=$3; rel=$4
h=$data/heldout
if ! grep -qF "  $rel/" "$h/lane-tree.manifest"; then
  echo "refused $t: $rel is not in the lane-tree manifest" >&2; exit 3
fi
for s in "$h/secret/sealed.json" "$h/seal.json"; do
  [ -f "$s" ] || continue
  if grep -qF "$t" "$s" || grep -qF "$(basename "$rel")" "$s"; then
    echo "refused $t: named in the seal list" >&2; exit 3
  fi
done
cd "$data/determinism/$set_name/$t/run" 2>/dev/null || { echo "refused $t: no golden capture" >&2; exit 3; }
# The run's own stdout: test-stdout.log, or for a multi-sif test the
# per-sif `<sif>-stdout.log` and `replay-stdout.log`; any that exist.
files=$(find . -maxdepth 1 -type f \( -name test-stdout.log -o -name '*-stdout.log' \) -printf '%P\n'; find . -name '*.result*' -type f)
[ -n "$files" ] || { echo "refused $t: no golden files in the capture" >&2; exit 3; }
tar cf - $files 2>/dev/null
REMOTE
) > "$dest/.fetch-$t.tar"
  rc=$?
  if [ $rc -ne 0 ]; then
    [ $rc -eq 3 ] || echo "failed $t: the copy on the host ended with status $rc" >&2
    rm -f "$dest/.fetch-$t.tar"
    status=1
    continue
  fi
  mkdir -p "$dest/$t/golden" && tar xf "$dest/.fetch-$t.tar" -C "$dest/$t/golden" && rm -f "$dest/.fetch-$t.tar"
  echo "fetched $t"
done
exit $status

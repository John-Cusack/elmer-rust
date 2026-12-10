#!/usr/bin/env bash
# SPDX-License-Identifier: LGPL-2.1-or-later
#
# fetch-golden.sh DEST TEST...
# fetch-golden.sh --check TEST...
#
# Copies each TEST's golden capture (test-stdout.log and its result files)
# from the oracle host into DEST/TEST/golden, but only after every check
# below passes for that test. Use it for every golden copy, never a bare
# tar or scp. A test that fails a check is skipped, with a message, and the
# script exits non-zero. With --check it runs the same checks, copies
# nothing, and prints one line per test: `TEST open` or `TEST refused`.
#
# 1. TEST is a ctest name in ctest-nonquick.txt or ctest-quick.txt (next to
#    this script). Its source directory is that entry's TEST_SOURCE: a
#    parallel `_npN` test shares the directory of its serial test. A
#    TEST_SOURCE outside the lane tree (the quick listing names the build's
#    own fem/tests) stands for the lane tree's fem/tests directory of the
#    same name.
# 2. That source directory is in the lane tree's manifest. Sealed tests are
#    removed from the lane tree.
# 3. The seal list does not seal the test. Each entry of the list names a
#    test directory (`dir`) and the ctest names it seals (`tests`); TEST is
#    sealed when an entry's dir equals TEST or its source directory's name,
#    or when TEST is among an entry's tests. The match is exact, never by
#    substring: Shell_with_Solid_Beam is not sealed by an entry for
#    Shell_with_Solid_Beam_EigenComplex. The host parses the list and
#    prints only yes or no, so nothing from the list leaves it. A list it
#    cannot parse, one with no entries, or no list at all refuses every
#    test.
#
# Environment: ORACLE_HOST (ssh target), ORACLE_DATA (the oracle data
# directory on that host), GOLDEN_SET (the determinism capture set,
# default nonquick-a).
set -u

here=$(cd "$(dirname "$0")" && pwd)
host=${ORACLE_HOST:?set ORACLE_HOST}
data=${ORACLE_DATA:?set ORACLE_DATA}
set_name=${GOLDEN_SET:-nonquick-a}
check=0
if [ "${1:-}" = "--check" ]; then
  check=1
  shift
  [ $# -ge 1 ] || { echo "usage: $0 --check TEST..." >&2; exit 2; }
  dest=
else
  [ $# -ge 2 ] || { echo "usage: $0 DEST TEST..." >&2; exit 2; }
  dest=$1
  shift
fi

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
    [ $check -eq 1 ] && echo "$t refused"
    status=1
    continue
  fi
  rel=${src#*/heldout/lane-tree/}
  if [ "$rel" = "$src" ]; then
    case $src in
      */fem/tests/*) rel=fem/tests/${src##*/fem/tests/} ;;
      *)
        echo "refused $t: its source $src is not in the lane tree" >&2
        [ $check -eq 1 ] && echo "$t refused"
        status=1
        continue
        ;;
    esac
  fi
  # The checks and the copy run on the host in one call: the copy happens
  # only if every check passes there.
  out=$dest/.fetch-$t.tar
  [ $check -eq 1 ] && out=/dev/null
  ssh -o ConnectTimeout=60 "$host" bash -s -- "$data" "$set_name" "$t" "$rel" "$check" < <(cat <<'REMOTE'
set -u
data=$1; set_name=$2; t=$3; rel=$4; check=$5
h=$data/heldout
if ! grep -qF "  $rel/" "$h/lane-tree.manifest"; then
  echo "refused $t: $rel is not in the lane-tree manifest" >&2; exit 3
fi
lists=0
for s in "$h/secret/sealed.json" "$h/seal.json"; do
  [ -f "$s" ] || continue
  lists=$((lists + 1))
  sealed=$(python3 - "$s" "$t" "$(basename "$rel")" <<'PY' 2>/dev/null
import json, sys
path, test, base = sys.argv[1:4]
try:
    with open(path) as f:
        data = json.load(f)
except Exception:
    print("error")
    sys.exit(0)
entries = []
def walk(x):
    if isinstance(x, dict):
        if "dir" in x or "tests" in x:
            entries.append(x)
        for v in x.values():
            walk(v)
    elif isinstance(x, list):
        for v in x:
            walk(v)
walk(data)
if not entries:
    print("error")
    sys.exit(0)
hit = False
for e in entries:
    tests = e.get("tests") or []
    if isinstance(tests, str):
        tests = [tests]
    if e.get("dir") in (test, base) or test in tests:
        hit = True
print("yes" if hit else "no")
PY
)
  case $sealed in
    no) ;;
    yes) echo "refused $t: sealed" >&2; exit 3 ;;
    *) echo "refused $t: the seal list $s could not be read" >&2; exit 3 ;;
  esac
done
[ $lists -gt 0 ] || { echo "refused $t: no seal list on the host" >&2; exit 3; }
[ "$check" = 1 ] && exit 0
cd "$data/determinism/$set_name/$t/run" 2>/dev/null || { echo "refused $t: no golden capture" >&2; exit 3; }
# The run's own stdout: test-stdout.log, or for a multi-sif test the
# per-sif `<sif>-stdout.log` and `replay-stdout.log`; any that exist.
files=$(find . -maxdepth 1 -type f \( -name test-stdout.log -o -name '*-stdout.log' \) -printf '%P\n'; find . -name '*.result*' -type f)
[ -n "$files" ] || { echo "refused $t: no golden files in the capture" >&2; exit 3; }
tar cf - $files 2>/dev/null
REMOTE
) > "$out"
  rc=$?
  if [ $check -eq 1 ]; then
    if [ $rc -eq 0 ]; then echo "$t open"; else echo "$t refused"; status=1; fi
    continue
  fi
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

#!/usr/bin/env python3
"""Grade an eigen case: mode by mode, the oracle's Tier-A bars compare
choices the eigenproblem leaves free.

An eigenvector's sign is arbitrary, and inside a cluster of equal
eigenvalues (the unit box's two bending modes, for one) so is any rotation;
an arm that finds one mode more or less than another also shifts every
later mode's index. Fortran's own arms differ in all three ways, so
sigma-table's per-mode sigma_F reaches O(1) on those modes and their Tier-A
bars pass anything. This check grades what is fixed instead:

1. eigenvalues: the candidate prints the same number of modes, each equal
   to the reference's within printed precision (7 digits, 1e-6 relative),
   except at a mode index where a sensitivity arm's eigenvalue differs from
   the reference's (Fortran found another mode there): that index is
   reported, not graded;
2. every mode: no field over its Tier-A bar (`elmer-oracle grade-fields`
   output, given as --grade), except modes in a cluster of 2+;
3. every cluster of equal eigenvalues, a single mode included: the
   candidate's modes lie in the reference's span. The distance is max over
   the candidate's modes of |w - P w|_inf / |w|_inf, P the orthogonal
   projector onto the reference modes, in node space over every
   displacement component. Its bar is made the way the oracle makes Tier-A
   bars (src/tolerance.rs): 10x the largest distance of the sensitivity
   arms' own modes from the reference (reference.sh's arms), the arms' modes matched by
   eigenvalue, not index, or 1e-10 where they agree exactly. As in the
   oracle's sigma-table (src/sigma.rs), a cluster that some arm does not
   match one for one (it found a mode more or less there) has no finite
   sigma_F and no Tier-A bar: it is reported, not graded, and its
   eigenvalues are still checked by 1.

  eigen.py --files REL[,REL...] --ref DIR --ref-log LOG --cand DIR
           --cand-log LOG --grade FILE [--arm DIR:LOG ...]
REL are the result files under each run DIR (one per partition in an MPI
run, concatenated in the order given); FILE holds grade-fields' output for
every one of them.
Prints one line per check and `eigen-pass` or `eigen-FAIL` last; exits 1
on a failure.
"""
import argparse
import re
import struct
import sys

import numpy as np

REL = 1e-6  # printed precision of EigenSolve's eigenvalue lines


def eigenvalues(log):
    """Real parts, from serial `EigenSolve: k: re im` or parallel
    `ParallelEigenSolve: k (re,im)` lines."""
    vals = []
    for line in open(log, errors="replace"):
        m = re.match(r"\s*EigenSolve:\s+\d+:\s+(\S+)\s+\S+", line) or re.match(
            r"\s*ParallelEigenSolve:\s+\d+\s+\(([^,]+),", line
        )
        if m:
            vals.append(float(m.group(1)))
    return vals


def read_result(path):
    """Binary Elmer result: [{name: node-space vector}] per saved step."""
    buf = open(path, "rb").read()
    nl = buf.index(b"\n")
    header = buf[:nl].decode().strip()
    if not header.startswith("BINARY 3.") or header[-1] != "L":
        sys.exit(f"{path}: not a little-endian binary result ({header!r})")
    pos = buf.index(b"\0", nl) + 1

    def cstring():
        nonlocal pos
        end = buf.index(b"\0", pos)
        s = buf[pos:end].decode()
        pos = end + 1
        return s

    def ints(n, fmt="i"):
        nonlocal pos
        size = struct.calcsize(fmt)
        out = struct.unpack_from(f"<{n}{fmt}", buf, pos)
        pos += n * size
        return out

    def perm_block(at=None):
        nonlocal pos
        saved = pos
        if at is not None:
            pos = at
        size, nnz = ints(2)
        pairs = np.frombuffer(buf, dtype="<i4", count=2 * nnz, offset=pos).reshape(nnz, 2)
        pos += 8 * nnz
        if at is not None:
            pos = saved
        return size, pairs

    steps = []
    while pos < len(buf):
        if cstring() != "Time:":
            sys.exit(f"{path}: expected a Time: block at byte {pos}")
        ints(2)
        ints(1, "d")
        fields = {}
        while pos < len(buf):
            probe = pos
            name = cstring()
            if name == "Time:":
                pos = probe
                break
            (size,) = ints(1)
            if size == 0:
                sys.exit(f"{path}: {name} has a NULL Perm, which this check does not read")
            if size == -1:
                (off,) = ints(1, "q")
                size, pairs = perm_block(off)
            else:
                pos -= 4
                size, pairs = perm_block()
            vals = np.frombuffer(buf, dtype="<f8", count=len(pairs), offset=pos)
            pos += 8 * len(pairs)
            node = np.zeros(size)
            node[pairs[:, 0] - 1] = vals[pairs[:, 1] - 1]
            fields[name] = node
        steps.append(fields)
    return steps


def read_run(run, rels):
    """Every result file of a run, steps joined field by field."""
    parts = [read_result(f"{run}/{rel}") for rel in rels]
    return [{n: np.concatenate([p[k][n] for p in parts]) for n in parts[0][k]} for k in range(len(parts[0]))]


def mode_vectors(steps, names):
    return np.column_stack([np.concatenate([s[n] for n in names]) for s in steps])


def distance(ref, cand):
    """max over cand's columns of |w - P w|_inf / |w|_inf, P onto span(ref)."""
    q, _ = np.linalg.qr(ref)
    worst = 0.0
    for w in cand.T:
        r = w - q @ (q.T @ w)
        worst = max(worst, np.abs(r).max() / np.abs(w).max())
    return worst


def clusters(vals):
    out, cur = [], [0]
    for i in range(1, len(vals)):
        if abs(vals[i] - vals[cur[0]]) <= REL * abs(vals[cur[0]]):
            cur.append(i)
        else:
            out.append(cur)
            cur = [i]
    out.append(cur)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--files", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--ref-log", required=True)
    ap.add_argument("--cand", required=True)
    ap.add_argument("--cand-log", required=True)
    ap.add_argument("--grade", required=True)
    ap.add_argument("--arm", action="append", default=[])
    a = ap.parse_args()
    ok = True

    rv, cv = eigenvalues(a.ref_log), eigenvalues(a.cand_log)
    same = lambda x, r: abs(x - r) <= REL * abs(r)
    arm_vals = [eigenvalues(spec.split(":")[1]) for spec in a.arm]
    unstable = [i + 1 for i, r in enumerate(rv) if any(len(v) <= i or not same(v[i], r) for v in arm_vals)]
    bad = [i + 1 for i, (r, c) in enumerate(zip(rv, cv)) if not same(c, r) and i + 1 not in unstable]
    if len(rv) != len(cv) or not rv or bad:
        print(f"eigenvalues: FAIL ({len(cv)} vs {len(rv)} modes, differing: {bad})")
        ok = False
    else:
        print(f"eigenvalues: {len(rv) - len(unstable)} modes equal within {REL:g}")
    if unstable:
        print(f"eigenvalues: modes {unstable} differ among the arms; not graded here")

    groups = clusters(rv)
    multi = {i for g in groups if len(g) > 1 for i in g}
    # grade-fields lines: "<field> step <k>: <kind>"
    over = sorted({int(m.group(1)) for m in re.finditer(r" step (\d+): ", open(a.grade).read())})
    alone = [k + 1 for k in over if k not in multi]
    if alone:
        print(f"modes over a Tier-A bar outside a cluster: FAIL {alone}")
        ok = False
    else:
        print(f"modes outside a cluster: Tier-A pass ({len(rv) - len(multi)} modes)")

    rels = a.files.split(",")
    ref = read_run(a.ref, rels)
    cand = read_run(a.cand, rels)
    names = sorted(n for n in ref[0] if re.fullmatch(r"displacement \d", n))
    arms, arm_names = [], []
    for spec in a.arm:
        arm_names.append(spec.split(":")[0].rstrip("/").split("/")[-3])
        run, log = spec.split(":")
        arms.append((read_run(run, rels), eigenvalues(log)))
    for g in groups:
        lo, hi = rv[g[0]] * (1 - REL), rv[g[0]] * (1 + REL)
        rmat = mode_vectors([ref[i] for i in g], names)
        sigmas, unmatched = [], []
        for name, (steps, vals) in zip(arm_names, arms):
            idx = [i for i, v in enumerate(vals) if lo <= v <= hi]
            if len(idx) == len(g):
                sigmas.append(distance(rmat, mode_vectors([steps[i] for i in idx], names)))
            else:
                unmatched.append(f"{name} has {len(idx)}")
        label = ("modes " if len(g) > 1 else "mode ") + ",".join(str(i + 1) for i in g)
        if unmatched or not arms:
            print(f"{label}: no Tier-A bar, structure differs among the arms ({', '.join(unmatched)}); not graded here")
            continue
        s = max(sigmas)
        bar = 10 * s if s > 0 else 1e-10
        d = distance(rmat, mode_vectors([cand[i] for i in g], names))
        verdict = "pass" if d <= bar else "FAIL"
        ok &= d <= bar
        print(f"{label}: subspace distance {d:.3e}, bar {bar:.3e} (sigma {s:.3e}, {len(sigmas)} arms): {verdict}")

    print("eigen-pass" if ok else "eigen-FAIL")
    sys.exit(0 if ok else 1)


main()

#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Find Toffoli compute/uncompute pairs that can become HMR + conditional CZ.

Criterion (state-level, no GF(2) overreach):
  * op i and op j are CCX (0x31) with the same (a,b,c);
  * c is not touched anywhere strictly between i and j;
  * a and b are never used as a *target* between i and j (control use is fine:
    taking a control does not change a basis value);
  * c is at |0> at op i, proven by "the last op touching c before i is R c"
    (or c is a magnitude-fresh qubit, we only accept the explicit reset case).

Then op j can be replaced by
    HMR c -> bit, PUSH_CONDITION bit, CZ a b, POP_CONDITION
which is exactly what kickmix's del_and emits (measured uncompute).

Usage: python ccx_hmrcz_pairs.py invsqrt.kmx [--all]
"""
import re
import sys

HDR = 23
ONEBY = ('X', 'Z', 'R', 'HMR', 'Z_POW', 'NEG', 'BIT_INVERT')
TWOBY = ('CX', 'CZ', 'SWAP')


def parse(path):
    lines = open(path).read().split('\n')
    ops = []
    for raw in lines[HDR:]:
        s = raw.strip()
        if not s:
            break
        toks = s.split()
        name = toks[0]
        args = toks[1:]
        qs, bits, ang = [], [], None
        for a in args:
            if a.startswith('q'):
                qs.append(int(a[1:]))
            elif a.startswith('b'):
                bits.append(int(a[1:]))
            elif a.startswith('r'):
                pass
            else:
                try:
                    ang = float(a)
                except ValueError:
                    pass
        ops.append((name, qs, bits, ang, s))
    return ops


def main(path):
    ops = parse(path)
    n = len(ops)
    print('%s: %d ops' % (path, n))

    # per-qubit appearance lists: (index, role) where role='t' target, 'c' control
    app = {}
    for i, (name, qs, bits, ang, s) in enumerate(ops):
        if name == 'CCX':
            app.setdefault(qs[0], []).append((i, 'c'))
            app.setdefault(qs[1], []).append((i, 'c'))
            app.setdefault(qs[2], []).append((i, 't'))
        elif name == 'CCZ':
            for q in qs:
                app.setdefault(q, []).append((i, 'c'))
        elif name == 'CSWAP':
            app.setdefault(qs[0], []).append((i, 'c'))
            app.setdefault(qs[1], []).append((i, 't'))
            app.setdefault(qs[2], []).append((i, 't'))
        elif name == 'CX':
            app.setdefault(qs[0], []).append((i, 'c'))
            app.setdefault(qs[1], []).append((i, 't'))
        elif name == 'CZ':
            app.setdefault(qs[0], []).append((i, 'c'))
            app.setdefault(qs[1], []).append((i, 'c'))
        elif name == 'SWAP':
            app.setdefault(qs[0], []).append((i, 't'))
            app.setdefault(qs[1], []).append((i, 't'))
        else:  # 1q op -> target
            for q in qs:
                app.setdefault(q, []).append((i, 't'))
    for q in app:
        app[q].sort()

    def touches_target(q, lo, hi):
        arr = app.get(q, [])
        for (i, role) in arr:
            if i <= lo:
                continue
            if i >= hi:
                break
            if role == 't':
                return i
        return None

    def any_touch(q, lo, hi):
        arr = app.get(q, [])
        for (i, role) in arr:
            if i <= lo:
                continue
            if i >= hi:
                break
            return i
        return None

    def prev_touch(q, idx):
        arr = app.get(q, [])
        prev = None
        for (i, role) in arr:
            if i < idx:
                prev = i
            else:
                break
        return prev

    # group CCX by ordered control pair + target
    groups = {}
    for i, (name, qs, bits, ang, s) in enumerate(ops):
        if name == 'CCX':
            key = (min(qs[0], qs[1]), max(qs[0], qs[1]), qs[2])
            groups.setdefault(key, []).append(i)

    cands = []
    for key, idxs in groups.items():
        a, b, c = key
        for m in range(len(idxs) - 1):
            i, j = idxs[m], idxs[m + 1]
            if any_touch(c, i, j) is not None:
                continue
            if touches_target(a, i, j) is not None:
                continue
            if touches_target(b, i, j) is not None:
                continue
            # also reject if a or b gets measured (HMR) inside
            bad = False
            for q in (a, b):
                arr = app.get(q, [])
                for (k, role) in arr:
                    if i < k < j and ops[k][0] == 'HMR':
                        bad = True
                        break
                if bad:
                    break
            if bad:
                continue
            p = prev_touch(c, i)
            pc = ops[p][0] if p is not None else None
            clean = (pc == 'R')
            cands.append((i, j, a, b, c, clean, j - i))

    print('candidate pairs: %d (clean-with-reset: %d)'
          % (len(cands), sum(1 for x in cands if x[5])))
    # rank: prefer short windows and clean resets
    cands.sort(key=lambda x: (not x[5], x[6]))
    for x in cands[:40]:
        i, j, a, b, c, clean, span = x
        print('  op %5d -> %5d  CCX(%d,%d,%d) span=%4d clean=%s | %s'
              % (i, j, a, b, c, span, clean, ops[i][4]))
    return cands


if __name__ == '__main__':
    main(sys.argv[1])

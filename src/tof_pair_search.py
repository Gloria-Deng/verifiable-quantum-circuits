#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Correct search for deletable Toffoli pairs.

A pair (i, j) of identical Toffoli-class gates with the same operand triple is
exactly cancelable when:
  * no op strictly between i and j touches the target c;
  * every op between i and j that touches a or b is a basis-permutation
    Clifford (X, Z, CX, CZ, SWAP), and the net GF(2) map of the window sends
    a -> a and b -> b.
Then c is unchanged, a and b come back, so the two gates compose to identity and
BOTH can be deleted (-2 Toffoli).

Usage: python tof_pair_search.py <file.kmb> [<file2.kmb> ...]
"""
import struct
import sys

import numpy as np

THREEQ = (0x30, 0x31, 0x32, 0xb0, 0xb1)
CLIFF2 = {0x20: 'cz', 0x21: 'cx', 0x22: 'swap'}
CLIFF1 = {0x10: 'z', 0x11: 'x'}


def load(path):
    b = open(path, 'rb').read()
    ver, nq, nb, nreg = struct.unpack('<IIII', b[16:32])
    hdr = struct.unpack('<QQQQQQQQQ', b[32:104])
    pos = 104
    packs = {}
    while pos + 16 <= len(b):
        t, l = struct.unpack('<QQ', b[pos:pos + 16])
        pos += 16
        packs.setdefault(t, []).append(b[pos:pos + l])
        pos += l
    return nq, hdr, {k: b''.join(v) for k, v in packs.items()}


def analyse(path):
    nq, hdr, packs = load(path)
    num_ops, n3, n2, n1, n1b, ncond, nang, ntags, ntagchars = hdr
    t = np.frombuffer(packs[1], dtype=np.uint8)
    ti = t.astype(np.int64)
    three = np.isin(ti, np.array(THREEQ))
    is2 = (~three) & ((ti & 0x20) != 0)
    is1 = (~three) & (~is2) & ((ti & 0x10) != 0)
    op3 = np.nonzero(three)[0].astype(np.int64)
    op2 = np.nonzero(is2)[0].astype(np.int64)
    op1 = np.nonzero(is1)[0].astype(np.int64)
    q3 = [np.frombuffer(packs[k], dtype=np.uint32).astype(np.int64) for k in (2, 3, 4)]
    q2 = [np.frombuffer(packs[k], dtype=np.uint32).astype(np.int64) for k in (5, 6)]
    q1 = [np.frombuffer(packs[7], dtype=np.uint32).astype(np.int64)]
    print('%s: ops=%d 3q=%d 2q=%d 1q=%d other=%d'
          % (path.split('/')[-1], num_ops, len(op3), len(op2), len(op1), num_ops - len(op3) - len(op2) - len(op1)))

    # per-qubit op lists
    touch = [[] for _ in range(nq)]
    for k in range(len(op3)):
        for q in (q3[0][k], q3[1][k], q3[2][k]):
            touch[q].append(int(op3[k]))
    for k in range(len(op2)):
        for q in (q2[0][k], q2[1][k]):
            touch[q].append(int(op2[k]))
    for k in range(len(op1)):
        touch[q1[0][k]].append(int(op1[k]))
    for q in range(nq):
        touch[q].sort()
    touch = [np.array(v, dtype=np.int64) for v in touch]

    # group 3q ops by (type, a, b, c)
    groups = {}
    for k in range(len(op3)):
        key = (int(ti[op3[k]]), int(q3[0][k]), int(q3[1][k]), int(q3[2][k]))
        groups.setdefault(key, []).append(k)
    multi = {k: v for k, v in groups.items() if len(v) > 1}
    print('   3q operand triples appearing >=2x: %d groups, %d ops'
          % (len(multi), sum(len(v) for v in multi.values())))

    # map op -> index of op in op arrays for gf2 replay
    valid = []
    for key, slots in multi.items():
        tpe, a, b, c = key
        for m in range(len(slots) - 1):
            i = int(op3[slots[m]])
            j = int(op3[slots[m + 1]])
            # c untouched strictly between
            tc = touch[c]
            lo = np.searchsorted(tc, i + 1)
            hi = np.searchsorted(tc, j)
            if hi > lo:
                continue
            # every op touching a or b in between must be basis-permutation Clifford
            ok = True
            for q in (a, b):
                tq = touch[q]
                for o in tq[np.searchsorted(tq, i + 1):np.searchsorted(tq, j)]:
                    ty = int(ti[o])
                    if ty not in CLIFF1 and ty not in CLIFF2:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue
            # replay window GF(2) on the union of qubits involved
            involved = set([a, b])
            for o in range(i + 1, j):
                pass
            val = {q: (1 << q, 0) for q in range(nq)}
            for o in range(i + 1, j):
                ty = int(ti[o])
                if ty == 0x21:
                    s = np.searchsorted(op2, o)
                    if s >= len(op2) or op2[s] != o:
                        ok = False
                        break
                    ctl, tgt = int(q2[0][s]), int(q2[1][s])
                    m1, b1 = val[tgt]
                    m2, b2 = val[ctl]
                    val[tgt] = (m1 ^ m2, b1 ^ b2)
                elif ty == 0x22:
                    s = np.searchsorted(op2, o)
                    x, y = int(q2[0][s]), int(q2[1][s])
                    val[x], val[y] = val[y], val[x]
                elif ty == 0x11:
                    s = np.searchsorted(op1, o)
                    q = int(q1[0][s])
                    m, bb = val[q]
                    val[q] = (m, bb ^ 1)
                elif ty == 0x10 or ty == 0x20:
                    pass
                # any other type in the window is fine as long as it does not
                # touch a, b (checked above) or c (checked above)
            if not ok:
                continue
            if val[a] == (1 << a, 0) and val[b] == (1 << b, 0):
                valid.append((i, j, tpe, a, b, c))
    print('   VALID deletable pairs: %d' % len(valid))
    for v in valid[:10]:
        print('      op %d <-> %d type=%#x q=(%d,%d,%d)' % (v[0], v[1], v[2], v[3], v[4], v[5]))
    return valid


if __name__ == '__main__':
    tot = 0
    for p in sys.argv[1:]:
        tot += len(analyse(p))
    print('TOTAL valid pairs:', tot)

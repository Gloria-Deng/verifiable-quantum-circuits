#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Find the repeated block structure of the invsqrt circuit.

The digit-step algorithm should repeat the same gate *pattern* many times with
shifted qubit indices, so the op-type stream is periodic while the qubit
operands are permuted.  Report autocorrelation peaks of the type stream and,
for the best periods, how the 3q operands map (offset pattern).
"""
import struct
import sys

import numpy as np

PATH = sys.argv[1] if len(sys.argv) > 1 else 'outputs'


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


nq, hdr, packs = load(PATH)
num_ops, n3, n2, n1, n1b, ncond, nang, ntags, ntagchars = hdr
t = np.frombuffer(packs[1], dtype=np.uint8)
q3 = [np.frombuffer(packs[k], dtype=np.uint32) for k in (2, 3, 4)]
q2 = [np.frombuffer(packs[k], dtype=np.uint32) for k in (5, 6)]
q1 = [np.frombuffer(packs[7], dtype=np.uint32)]

print('ops=%d n3=%d n2=%d n1=%d n1b=%d ncond=%d' % (num_ops, n3, n2, n1, n1b, ncond))

# type-stream autocorrelation
N = len(t)
best = []
for d in range(50, 6000):
    m = N - d
    if m < 2000:
        break
    eq = float(np.mean(t[:m] == t[d:]))
    best.append((eq, d))
best.sort(reverse=True)
print('\ntop type-stream periodicities (fraction identical, shift):')
for eq, d in best[:15]:
    print('   d=%5d  match=%.4f   blocks=%.2f' % (d, eq, N / d))

# for the top few, look at the 3q operand offsets
op3 = np.nonzero((t.astype(np.int64) & 0x30) == 0x30)[0]
print('\n3q operand mapping for the best periods:')
for eq, d in best[:4]:
    # 3q ops at i and i+d
    a = np.searchsorted(op3, op3)
    idx = np.searchsorted(op3, op3 + d)
    ok = idx < len(op3)
    ok[ok] &= (op3[np.clip(idx, 0, len(op3) - 1)][ok] == op3[ok] + d)
    if ok.sum() == 0:
        continue
    src = np.nonzero(ok)[0]
    dst = idx[src]
    print('   d=%5d pairs=%6d' % (d, len(src)))
    for name, arr in (('a', q3[0]), ('b', q3[1]), ('c', q3[2])):
        delta = arr[dst].astype(np.int64) - arr[src].astype(np.int64)
        u, c = np.unique(delta, return_counts=True)
        top = sorted(zip(c.tolist(), u.tolist()), reverse=True)[:4]
        print('      %s deltas: %s' % (name, top))

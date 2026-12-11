#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Probe pack8/pack9 semantics, then write the 3-pair deletion variant.

Probe: build circuits with a controlled number of 1q-measure ops and CCXs and
report (n1b, ncond) so we know whether 3q gates consume pack8 / pack9 entries.

Then: delete the second CCX of the three recorded pairs in invsqrt.kmb and
reload to confirm the Toffoli count drops by exactly 3.
"""
import os
import struct
import sys

import numpy as np

MAGIC = bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')


def load(path):
    b = open(path, 'rb').read()
    assert b[:16] == MAGIC
    ver, nq, nb, nreg = struct.unpack('<IIII', b[16:32])
    hdr = list(struct.unpack('<QQQQQQQQQ', b[32:104]))
    pos, packs = 104, {}
    while pos + 16 <= len(b):
        t, l = struct.unpack('<QQ', b[pos:pos + 16])
        pos += 16
        packs.setdefault(t, []).append(b[pos:pos + l])
        pos += l
    return dict(ver=ver, nq=nq, nb=nb, nreg=nreg, hdr=hdr,
                packs={k: b''.join(v) for k, v in packs.items()})


def probe():
    from kickmix import CircuitBuilder
    print('--- probe pack8 / pack9 ---')
    for nhmr, nccx in ((0, 0), (3, 0), (3, 5), (0, 5), (3, 5)):
        cb = CircuitBuilder(6)
        bits = cb.alloc_bits(3) if nhmr else []
        for k in range(nccx):
            cb.ccx(0, 1, 2)
        for k in range(nhmr):
            cb.hmr(3, bits[k])
        p = '/tmp/probe_%d_%d.kmb' % (nhmr, nccx)
        cb.save(p)
        d = load(p)
        n = d['hdr']
        print('  hmr=%d ccx=%d -> n1=%d n3=%d n1b=%d ncond=%d nb=%d'
              % (nhmr, nccx, n[3], n[1], n[4], n[5], d['nb']))
        os.remove(p)


def write_pairs(src, dst, drop_ops):
    d = load(src)
    h = d['hdr']
    num_ops, n3, n2, n1, n1b, ncond, nang, ntags, ntagchars = h
    types = bytearray(d['packs'][1])
    q3 = [np.frombuffer(d['packs'][k], dtype=np.uint32).copy() for k in (2, 3, 4)]
    # map op index -> slot in 3q arrays
    ti = np.frombuffer(bytes(types), dtype=np.uint8).astype(np.int64)
    three = np.isin(ti, np.array([0x30, 0x31, 0x32, 0xb0, 0xb1]))
    op3 = np.nonzero(three)[0]
    slot_of = {int(o): k for k, o in enumerate(op3)}
    for o in drop_ops:
        print('  op %d type=%#x q=(%d,%d,%d)'
              % (o, ti[o], q3[0][slot_of[o]], q3[1][slot_of[o]], q3[2][slot_of[o]]))
    keep = np.ones(len(op3), dtype=bool)
    for o in drop_ops:
        keep[slot_of[o]] = False
    newq3 = [a[keep] for a in q3]
    for o in sorted(drop_ops, reverse=True):
        del types[o]
    h2 = [num_ops - len(drop_ops), n3 - len(drop_ops), n2, n1, n1b, ncond, nang, ntags, ntagchars]
    packs = dict(d['packs'])
    packs[1] = bytes(types)
    for k, arr in zip((2, 3, 4), newq3):
        packs[k] = arr.tobytes()
    out = bytearray()
    out += MAGIC
    out += struct.pack('<IIII', d['ver'], d['nq'], d['nb'], d['nreg'])
    out += struct.pack('<QQQQQQQQQ', *h2)
    for t in sorted(packs):
        out += struct.pack('<QQ', t, len(packs[t]))
        out += packs[t]
    open(dst, 'wb').write(bytes(out))
    print('  wrote %s (%d bytes), num_ops=%d n3=%d' % (dst, len(out), h2[0], h2[1]))


def stats(path):
    from kickmix import Circuit
    c = Circuit.load(path)
    s = c.operation_statistics()
    print('  reloaded: nq=%d ops=%d' % (c.num_qubits, c.num_ops))
    print('   ', s)


if __name__ == '__main__':
    probe()
    print('--- 3-pair deletion ---')
    write_pairs('invsqrt.kmb', 'invsqrt_3pair.kmb', [748, 34890, 34941])
    stats('invsqrt.kmb')
    stats('invsqrt_3pair.kmb')

#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Strict exact-cancellation scanner / deleter for .kmb circuits.

A pair is (i, j), i < j, such that:
  * op i and op j are the same gate type and the same operands (same qubit tuple)
  * no op strictly between i and j touches ANY of those qubits
Then op i ; ops... ; op j == identity (nothing in between touches the operands),
so both ops can be deleted.  Safe for every gate type, no measurement tricks.

Usage:
  python kmb_cancel.py scan   <file.kmb>
  python kmb_cancel.py delete <file.kmb> <out.kmb>
"""
import struct
import sys

import numpy as np

MAGIC = bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
SHIFT = 27
MASK = (1 << SHIFT) - 1


def parse(blob):
    ver, nq, nb, nreg = struct.unpack('<IIII', blob[16:32])
    hdr = struct.unpack('<QQQQQQQQQ', blob[32:104])
    pos = 104
    packs = {}
    tail = b''
    while pos + 16 <= len(blob):
        ptype, plen = struct.unpack('<QQ', blob[pos:pos + 16])
        pos += 16
        if pos + plen > len(blob):
            tail = blob[pos:]
            break
        packs.setdefault(ptype, []).append(blob[pos:pos + plen])
        pos += plen
    for k in list(packs):
        packs[k] = b''.join(packs[k])
    return (ver, nq, nb, nreg), hdr, packs


def op_tables(packs, num_ops):
    types = np.frombuffer(packs[1], dtype=np.uint8)
    assert len(types) == num_ops, (len(types), num_ops)
    t = types.astype(np.int64)
    is3 = (t & 0x30) == 0x30
    is2 = (~is3) & ((t & 0x20) != 0)
    is1 = (~is3) & (~is2) & ((t & 0x10) != 0)
    other = (~is3) & (~is2) & (~is1)
    op3 = np.nonzero(is3)[0]
    op2 = np.nonzero(is2)[0]
    op1 = np.nonzero(is1)[0]
    q3 = [np.frombuffer(packs[k], dtype=np.uint32).astype(np.int64) for k in (2, 3, 4)]
    q2 = [np.frombuffer(packs[k], dtype=np.uint32).astype(np.int64) for k in (5, 6)]
    q1 = [np.frombuffer(packs[7], dtype=np.uint32).astype(np.int64)]
    return t, (op3, q3), (op2, q2), (op1, q1), np.nonzero(other)[0]


def build_keys(op3, q3, op2, q2, op1, q1):
    """sorted keys = (qubit << SHIFT) | op_index, plus a tag for which class."""
    ks = []
    for ops, arrs in ((op3, q3), (op2, q2), (op1, q1)):
        for arr in arrs:
            ks.append((arr << SHIFT) | ops)
    return np.concatenate(ks)


def next_touch(keys_sorted, qubit, op_index):
    """first key >= (qubit<<SHIFT)|(op_index+1)"""
    q = (qubit << SHIFT) | (op_index + 1)
    p = np.searchsorted(keys_sorted, q, side='left')
    p = np.minimum(p, len(keys_sorted) - 1)
    k = keys_sorted[p]
    ok = (k >> SHIFT) == qubit
    return np.where(ok, k & MASK, np.int64(-1))


def find_pairs(t, op3, q3, op2, q2, op1, q1):
    keys = build_keys(op3, q3, op2, q2, op1, q1)
    keys.sort()
    a, b, c = q3
    n1 = next_touch(keys, a, op3)
    n2_ = next_touch(keys, b, op3)
    n3_ = next_touch(keys, c, op3)
    nxt = np.minimum(np.minimum(n1, n2_), n3_)
    # map op index -> slot in 3q arrays
    slot = np.full(t.shape[0], -1, dtype=np.int64)
    slot[op3] = np.arange(len(op3))
    valid = nxt >= 0
    cand = np.nonzero(valid)[0]
    jn = nxt[cand]
    sj = slot[np.clip(jn, 0, t.shape[0] - 1)]
    ok = (sj >= 0)
    cand, jn, sj = cand[ok], jn[ok], sj[ok]
    same_type = t[cand] == t[jn]
    same_q = (a[sj] == a[cand]) & (b[sj] == b[cand]) & (c[sj] == c[cand])
    keep = same_type & same_q
    return cand[keep], jn[keep]


def main():
    mode = sys.argv[1]
    path = sys.argv[2]
    blob = open(path, 'rb').read()
    (ver, nq, nb, nreg), hdr, packs = parse(blob)
    num_ops, n3, n2, n1, n1b, ncond, nang, ntags, ntagchars = hdr
    t, (op3, q3), (op2, q2), (op1, q1), other = op_tables(packs, num_ops)
    i, j = find_pairs(t, op3, q3, op2, q2, op1, q1)
    hist = {}
    for k in range(len(i)):
        key = int(t[i[k]])
        hist[key] = hist.get(key, 0) + 1
    print('%s: q=%d ops=%d 3q=%d 2q=%d 1q=%d other=%d' % (path, nq, num_ops, n3, n2, n1, len(other)))
    print('strict cancel pairs: %d   by type: %s' % (len(i), {hex(k): v for k, v in sorted(hist.items())}))
    for k in range(min(12, len(i))):
        s = np.searchsorted(op3, i[k])
        print('   op %d <-> %d  type=%#04x q=(%d,%d,%d)'
              % (i[k], j[k], int(t[i[k]]), int(q3[0][s]), int(q3[1][s]), int(q3[2][s])))
    if mode != 'delete' or len(i) == 0:
        return
    out = sys.argv[3]
    # greedy non-overlapping selection
    used = np.zeros(t.shape[0], dtype=bool)
    keep_i = []
    for k in range(len(i)):
        if used[i[k]] or used[j[k]]:
            continue
        used[i[k]] = True
        used[j[k]] = True
        keep_i.append((int(i[k]), int(j[k])))
    removed = np.zeros(t.shape[0], dtype=bool)
    for p, q in keep_i:
        removed[p] = True
        removed[q] = True
    print('deleting %d pairs = %d ops' % (len(keep_i), int(removed.sum())))
    types_new = np.frombuffer(packs[1], dtype=np.uint8)[~removed]
    slot = np.full(t.shape[0], -1, dtype=np.int64)
    slot[op3] = np.arange(len(op3))
    drop3 = removed[op3]
    new_hdr = (int(num_ops - removed.sum()), int(n3 - drop3.sum()), n2, n1, n1b, ncond, nang, ntags, ntagchars)
    out_packs = {}
    for pk, data in packs.items():
        if pk == 1:
            out_packs[pk] = types_new.tobytes()
        elif pk in (2, 3, 4):
            arr = np.frombuffer(data, dtype=np.uint32)[~drop3]
            out_packs[pk] = arr.tobytes()
        else:
            out_packs[pk] = data
    with open(out, 'wb') as f:
        f.write(MAGIC)
        f.write(struct.pack('<IIII', ver, nq, nb, nreg))
        f.write(struct.pack('<QQQQQQQQQ', *new_hdr))
        for pk in sorted(out_packs):
            f.write(struct.pack('<QQ', pk, len(out_packs[pk])))
            f.write(out_packs[pk])
    print('wrote', out)
    (ver2, nq2, nb2, nr2), hdr2, packs2 = parse(open(out, 'rb').read())
    print('re-read: nq=%d hdr=%s pack lens=%s' % (nq2, hdr2, {k: len(v) for k, v in sorted(packs2.items())}))


if __name__ == '__main__':
    main()

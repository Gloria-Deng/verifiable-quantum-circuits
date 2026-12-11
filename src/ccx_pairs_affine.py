#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Relaxed search: CCX pairs whose window preserves a AND b (identity or swap).

For a pair CCX(a,b,c) at i<j:
  * c must be untouched in (i,j);
  * every op in (i,j) that touches a or b must be affine (CX/X/SWAP/CZ/Z/Z_POW/CCZ
    acting on a,b as controls or targets) - no CCX/CSWAP/HMR touching them;
  * the net affine map on {a,b} must be identity or the swap a<->b, with zero
    constant terms.
Then the AND a*b is the same function at i and j, so the second CCX is the
uncompute and can be replaced by HMR(c) + conditional CZ(a,b).
"""
import collections
import sys


def parse(path):
    lines = open(path).read().split('\n')
    ops = []
    for raw in lines:
        s = raw.strip()
        if not s:
            continue
        if s.startswith('APPEND_TO_REGISTER') or s.startswith('REGISTER'):
            continue
        toks = s.split()
        name = toks[0]
        qs = [int(t[1:]) for t in toks[1:] if t[0] == 'q']
        ops.append((name, qs))
    return ops


def net_map(ops, i, j, a, b):
    """Affine map of the window on qubits a,b. Returns (ok, desc)."""
    # represent value of wire a as (mask_a, mask_b, const)
    va = (1 << a, 0, 0)
    vb = (0, 1 << b, 0)
    for k in range(i + 1, j):
        name, qs = ops[k]
        if a not in qs and b not in qs:
            continue
        if name == 'CX':
            c0, t0 = qs[0], qs[1]
            if t0 == a:
                va = (va[0] ^ (vb[0] if c0 == b else (1 << c0)), va[1] ^ (vb[1] if c0 == b else 0),
                      va[2] ^ (vb[2] if c0 == b else 0))
            if t0 == b:
                vb = (vb[0] ^ (va[0] if c0 == a else (1 << c0)), vb[1] ^ (va[1] if c0 == a else 0),
                      vb[2] ^ (va[2] if c0 == a else 0))
        elif name == 'SWAP':
            x, y = qs[0], qs[1]
            if {x, y} == {a, b}:
                va, vb = vb, va
            else:
                return False, 'swap with outsider'
        elif name == 'X':
            q = qs[0]
            if q == a:
                va = (va[0], va[1], va[2] ^ 1)
            else:
                vb = (vb[0], vb[1], vb[2] ^ 1)
        elif name in ('Z', 'Z_POW', 'CZ', 'CCZ'):
            pass  # diagonal: values unchanged
        else:
            return False, 'nonaffine op %s' % name
    ident = va == (1 << a, 0, 0) and vb == (0, 1 << b, 0)
    swap = va == (0, 1 << b, 0) and vb == (1 << a, 0, 0)
    return (ident or swap), ('identity' if ident else 'swap' if swap else 'other')


def analyse(path):
    ops = parse(path)
    ccx = []
    for i, (name, qs) in enumerate(ops):
        if name == 'CCX':
            ccx.append((i, qs[0], qs[1], qs[2]))
    groups = collections.defaultdict(list)
    for i, a, b, c in ccx:
        groups[(min(a, b), max(a, b), c)].append(i)
    out = []
    for (a, b, c), idxs in groups.items():
        for m in range(len(idxs) - 1):
            i, j = idxs[m], idxs[m + 1]
            # c untouched?
            hit = False
            for k in range(i + 1, j):
                if c in ops[k][1]:
                    hit = True
                    break
            if hit:
                continue
            ok, desc = net_map(ops, i, j, a, b)
            if ok:
                out.append((i, j, a, b, c, desc))
    print('%s: %d CCX, %d candidate pairs' % (path.split('/')[-1], len(ccx), len(out)))
    for x in out[:20]:
        print('   op %5d -> %-5d CCX(%d,%d,%d)  %s' % (x[0], x[1], x[2], x[3], x[4], x[5]))
    return out


if __name__ == '__main__':
    tot = 0
    for p in sys.argv[1:]:
        tot += len(analyse(p))
    print('TOTAL', tot)

"""Prove local CCX-to-CX substitutions and rewrite the Kickmix operand streams."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import mmap
import struct

import numpy as np


WINDOW = struct.Struct('<QII')
GATE = struct.Struct('<IIIIII')
HEADER = struct.Struct('<16sIIIIQQQQQQQQQ')
PACKET = struct.Struct('<QQ')
ZERO = frozenset()
ONE = frozenset({0})


class Algebra:
    """Square-free Boolean polynomials, with opaque variables for expensive products."""

    def __init__(self):
        self.next_variable = 1
        self.large_products = {}

    def variable(self):
        result = frozenset({self.next_variable})
        self.next_variable <<= 1
        return result

    def product(self, a, b):
        if not a or not b:
            return ZERO
        if a == ONE or a == b:
            return b
        if b == ONE:
            return a
        if len(a) * len(b) > 512:
            operands = frozenset((a, b))
            if operands not in self.large_products:
                self.large_products[operands] = self.variable()
            return self.large_products[operands]
        terms = set()
        for x in a:
            for y in b:
                term = x | y
                if term in terms:
                    terms.remove(term)
                else:
                    terms.add(term)
        return frozenset(terms)


def certify(candidate):
    position, source, window = candidate
    algebra = Algebra()
    product = algebra.product
    quantum, classical = {}, {}
    active, stack = ONE, []

    def get(register, wire):
        if wire not in register:
            register[wire] = algebra.variable()
        return register[wire]

    def update(register, wire, change):
        register[wire] = get(register, wire) ^ change

    def store(register, wire, value, enabled):
        register[wire] = value if enabled == ONE else get(register, wire) ^ product(
            get(register, wire) ^ value, enabled,
        )

    for code, a, b, c, bit, condition in window[:-1]:
        enabled = product(active, get(classical, condition)) if code & 0x80 else active
        gate = code & 0x7f
        if code == 0x81:
            stack.append(active)
            active = enabled
        elif code == 0x01:
            if stack:
                active = stack.pop()
            else:
                quantum.clear()
                classical.clear()
                active = ONE
        elif gate == 0x11:
            update(quantum, a, enabled)
        elif gate == 0x21:
            update(quantum, b, product(get(quantum, a), enabled))
        elif gate == 0x31:
            update(quantum, c, product(product(get(quantum, a), get(quantum, b)), enabled))
        elif gate in (0x22, 0x32):
            left, right = (a, b) if gate == 0x22 else (b, c)
            control = enabled if gate == 0x22 else product(enabled, get(quantum, a))
            delta = product(get(quantum, left) ^ get(quantum, right), control)
            update(quantum, left, delta)
            update(quantum, right, delta)
        elif gate in (0x12, 0x50):
            store(quantum, a, ZERO, enabled)
            if gate == 0x50:
                store(classical, bit, algebra.variable(), enabled)
        elif gate in (0x40, 0x41, 0x42):
            if gate == 0x42:
                update(classical, bit, enabled)
            else:
                store(classical, bit, ZERO if gate == 0x40 else ONE, enabled)
        elif gate not in (0, 6, 7, 0x10, 0x13, 0x20, 0x30):
            return None
    code, a, b, target, _, condition = window[-1]
    assert code & 0x7f == 0x31 and source != target
    enabled = product(active, get(classical, condition)) if code & 0x80 else active
    difference = product(get(quantum, a), get(quantum, b)) ^ get(quantum, source)
    if not product(enabled, difference):
        return position, source, target
    return None


def samples(path):
    with path.open('rb') as stream:
        while header := stream.read(WINDOW.size):
            position, source, count = WINDOW.unpack(header)
            payload = stream.read((count + 1) * GATE.size)
            yield position, source, list(GATE.iter_unpack(payload))


def rewrite(original, output, patches):
    with original.open('rb') as file, mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ) as circuit:
        header = list(HEADER.unpack_from(circuit))
        offset = HEADER.size
        for _ in range(header[4]):
            _, length = PACKET.unpack_from(circuit, offset)
            offset += PACKET.size + length
        packet_start = offset
        packets = {}
        while offset < len(circuit):
            kind, length = PACKET.unpack_from(circuit, offset)
            offset += PACKET.size
            packets[kind] = offset, length
            offset += length

        opcode_start, opcode_count = packets[1]
        opcodes = np.frombuffer(circuit, dtype=np.uint8, count=opcode_count, offset=opcode_start).copy()
        two, three, before = 0, 0, 0
        removed, inserted = [], []
        for position, control, target in patches:
            region = opcodes[before:position] & 0x30
            two += np.count_nonzero(region == 0x20)
            three += np.count_nonzero(region == 0x30)
            if opcodes[position] & 0x7f != 0x31:
                raise ValueError(f'Unexpected operation at {position}')
            removed.append(three)
            inserted.append((two, control, target))
            opcodes[position] = (opcodes[position] & 0x80) | 0x21
            three += 1
            before = position + 1
        header[6] -= len(patches)
        header[7] += len(patches)

        with output.open('wb') as out:
            out.write(HEADER.pack(*header))
            out.write(circuit[HEADER.size:packet_start])
            for kind, (start, length) in packets.items():
                if kind == 1:
                    data = opcodes.tobytes()
                elif kind in (2, 3, 4, 5, 6):
                    old = np.frombuffer(circuit, dtype='<u4', count=length // 4, offset=start)
                    if kind < 5:
                        data = np.delete(old, removed).astype('<u4', copy=False).tobytes()
                    else:
                        data = np.insert(old, [row[0] for row in inserted],
                                         [row[kind - 4] for row in inserted]).astype('<u4', copy=False).tobytes()
                    del old
                else:
                    data = circuit[start:start + length]
                out.write(PACKET.pack(kind, len(data)))
                out.write(data)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('original', type=Path)
    parser.add_argument('windows', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--comparison-windows', type=Path,
                        help='Generate an experimental candidate from agreements on two sample panels')
    args = parser.parse_args()
    if args.comparison_windows is None:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            attempts = list(pool.map(certify, samples(args.windows), chunksize=8))
        patches = sorted(result for result in attempts if result is not None)
        print(f'Proved {len(patches)} of {len(attempts)} proposed substitutions', flush=True)
    else:
        first = {(position, source, window[-1][3]) for position, source, window in samples(args.windows)}
        second = {(position, source, window[-1][3]) for position, source, window in samples(args.comparison_windows)}
        patches = sorted(first & second)
        print(f'{len(patches)} experimental substitutions agreed on both panels', flush=True)
    if patches:
        rewrite(args.original, args.output, patches)
        print(f'Wrote {args.output}', flush=True)


if __name__ == '__main__':
    main()

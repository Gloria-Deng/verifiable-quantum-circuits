import collections
import sys

path = sys.argv[1]
lines = open(path).read().split('\n')
ops = [l.strip() for l in lines if l.strip() and not l.startswith('APPEND_TO_REGISTER') and not l.startswith('REGISTER')]
ccx = []
for i, s in enumerate(ops):
    t = s.split()
    if t[0] == 'CCX':
        ccx.append((i, tuple(int(x[1:]) for x in t[1:5])))

groups = collections.defaultdict(list)
for i, trip in ccx:
    key = (min(trip[0], trip[1]), max(trip[0], trip[1]), trip[2])
    groups[key].append(i)

print('total CCX', len(ccx), 'distinct triples', len(groups))
print('histogram of occurrences per triple:', collections.Counter(len(v) for v in groups.values()))
dups = [(k, v) for k, v in groups.items() if len(v) > 1]
print('duplicated triples:', len(dups))
for k, v in sorted(dups, key=lambda kv: -len(kv[1]))[:10]:
    print('  ', k, 'at', v[:6], '...' if len(v) > 6 else '')
# target reuse stats: how many CCX targets appear more than once as target
st = collections.Counter()
for i, trip in ccx:
    st[trip[2]] += 1
print('CCX targets used >1 time:', sum(1 for v in st.values() if v > 1), 'of', len(st))
print('max target reuse:', st.most_common(3))

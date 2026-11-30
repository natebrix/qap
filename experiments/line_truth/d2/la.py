#!/usr/bin/env python3
"""la.py: would the run's own rule, at no cost, find the line the firing finds? Rule 10 scores every line by
sum of exp(L x a child's QPB shortfall / the node's QPB gap), L = 32 in the runs, and takes r31 at every
depth-2 node of wil50; DNN strong branching with the exponential score takes c9. At each of e2e.sh's four
nodes, from rule 10's own cells (la/TAG.la.txt, written by QAP_LA_TRACE): the line each L takes and where r31
and c9 rank; and, cell by cell over the lines the firing solved in full (runs/TAG.progress.txt), a child's QPB
shortfall against its shortfall after 150 DNN iterations: the rank correlation within a line, and each line's
mean of both. If no L finds c9 and the two shortfalls rank the lines differently, the choice is the bound's,
not the score's."""
import os, glob, collections
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
LS = (1, 2, 4, 8, 16, 32, 64, 128, 256)
def rank(v): return np.argsort(np.argsort(v))
for f in sorted(glob.glob(os.path.join(D, 'la', '*.la.txt'))):
    tag = os.path.basename(f)[:-len('.la.txt')]; node = tag.replace('-', ':').replace('_', ','); cells = {}; gap = None
    for ln in open(f):
        t = ln.split()
        if t[0] == 'la': gap = float(t[4])
        elif t[0] == 'la-cell': a, b = map(int, t[1].split(':')); cells[(a, b)] = float(t[2])
    nr = collections.Counter(a for a, b in cells); nc = collections.Counter(b for a, b in cells); full = max(max(nr.values()), max(nc.values()))
    lines = {'r%d' % a: np.array([s for q, s in cells.items() if q[0] == a]) for a in nr if nr[a] == full}
    lines.update({'c%d' % b: np.array([s for q, s in cells.items() if q[1] == b]) for b in nc if nc[b] == full})
    smax = max(cells.values())
    print(f"\n{node}: QPB gap {gap:.0f}, {len(cells)} cells, {len(lines)} lines; a child's QPB shortfall {min(cells.values()):.0f} to {smax:.0f}, dropped by QPB {sum(s <= 0 for s in cells.values())}")
    for L in LS:
        sc = {l: float(np.exp(L * (v[v > 0] - smax) / gap).sum()) for l, v in lines.items()}; o = sorted(sc, key=sc.get)
        print(f"  L {L:3d}: takes {o[0]:4s}; r31 is {o.index('r31') + 1} of {len(o)}, c9 is {o.index('c9') + 1}; the first five: {' '.join(o[:5])}")
    fir = collections.defaultdict(dict)
    p = os.path.join(D, 'runs', tag + '.progress.txt')
    if not os.path.exists(p): continue
    for ln in open(p):
        t = ln.split()
        if t[0] != 'sb-child': continue
        a, b = map(int, t[4].split(':')); s = 0.0 if t[12] == '1' else max(float(t[8]) - float(t[10]), 0.0)
        fir['r%d' % a][(a, b)] = s; fir['c%d' % b][(a, b)] = s
    print("  the lines the firing solved in full: line, children, mean QPB shortfall, mean DNN shortfall (150 its), open after DNN, rank correlation of the two within the line")
    for l in sorted(fir, key=lambda l: np.mean(list(fir[l].values()))):
        q = [c for c in fir[l] if c in cells]
        if len(fir[l]) < full or len(q) < full: continue
        x = np.array([cells[c] for c in q]); y = np.array([fir[l][c] for c in q])
        print(f"    {l:4s} {len(q):3d} {x.mean():8.1f} {y.mean():8.1f} {int((y > 0).sum()):4d} {np.corrcoef(rank(x), rank(y))[0, 1]:6.2f}")

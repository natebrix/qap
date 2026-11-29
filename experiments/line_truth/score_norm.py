#!/usr/bin/env python3
"""score_norm.py: the exponential score, sum of exp(L s / unit) - 1, with two units: the node's largest child
shortfall (smax, known only after every child is solved) and the node's own gap (cutoff less the node's bound,
known before any child solve, which sb.early needs). A power's choice does not depend on the unit; the
exponential's does. For every firing here (wil50 depth 2, sko42 depth 2, wil50 depth 1): the node's gap from
the firing's trace (relative gap x (incumbent - root bound) - 1.95), each L's line by both units, and that
line's price over the run's line's by the set's own size law (slope only: the intercept cancels).
Reads the firings alone (no tree): the run's line is r31 (wil50 d2), r45 (wil50 d1), and at sko42 the line
lines_price_s42.txt names."""
import os, glob, math, collections
import numpy as np
H = os.path.dirname(os.path.abspath(__file__))
S42 = {'22:0,40:41': 'c35', '22:0,24:41': 'c35', '22:0,10:41': 'c6', '22:1,21:0': 'c6', '22:7,21:0': 'c35', '22:0,28:41': 'c35', '22:7,15:0': 'c35', '22:1,15:0': 'c6'}
SETS = (('wil50 depth 2', 'd2/runs/*.progress.txt', 0.0262, lambda n: 'r31'),
        ('sko42 depth 2', 's42/runs/*.progress.txt', 0.0412, lambda n: S42.get(n)),
        ('wil50 depth 1', '../wil50_sb/runs/21-*.progress.txt', 0.0303, lambda n: 'r45'))
LS = (3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 8, 9, 10)
def firing(f):
    cells = {}; root = cut = None
    for ln in open(f):
        t = ln.split()
        if t[0] != 'sb-child': continue
        a, b = t[4].split(':'); cells[(int(a), int(b))] = 0.0 if t[12] == '1' else max(float(t[8]) - float(t[10]), 0.0)
        root = float(t[2]); cut = float(t[8])
    gap = None
    sb = f.replace('.progress.txt', '.sb.txt')
    if os.path.exists(sb):
        for ln in open(sb):
            t = ln.split()
            if t and t[0] == 'sb': gap = float(t[t.index('gap') + 1])
    nf = collections.Counter(a for a, b in cells); nl = collections.Counter(b for a, b in cells); full = max(max(nf.values()), max(nl.values()))
    lines = {'r%d' % a: np.array([s for q, s in cells.items() if q[0] == a]) for a in nf if nf[a] == full}
    lines.update({'c%d' % b: np.array([s for q, s in cells.items() if q[1] == b]) for b in nl if nl[b] == full})
    return lines, (gap * (cut + 1.95 - root) - 1.95 if gap is not None else None)
for name, pat, k, runline in SETS:
    print(f"\n{name} (size law's slope {k}):")
    tot = {(u, L): [0.0, 0] for u in 'sg' for L in LS}; ratios = []
    for f in sorted(glob.glob(os.path.join(H, pat))):
        tag = os.path.basename(f).split('.')[0]
        if tag.count('_') > (1 if 'depth 2' in name else 0): continue  # a variant (_i300)
        node = tag.replace('-', ':').replace('_', ','); lines, gap = firing(f); run = runline(node)
        if run not in lines or gap is None: continue
        smax = max(v.max() for v in lines.values()); pr = {l: float(np.exp(k * v[v > 0]).sum()) for l, v in lines.items()}
        ratios.append(gap / smax); out = []
        for u, unit in (('s', smax), ('g', gap)):
            row = []
            for L in LS:
                sc = {l: float(np.expm1(L * v / unit).sum()) for l, v in lines.items()}; b = min(sc, key=sc.get)
                tot[(u, L)][0] += pr[b] / pr[run]; tot[(u, L)][1] += 1; row.append(b)
            out.append(row)
        best = min(pr, key=pr.get)
        print(f"  {node}: gap {gap:.0f}, largest shortfall {smax:.0f} ({gap/smax:.2f}), slope x gap {k*gap:.1f}; cheapest {best} ({pr[best]/pr[run]:.2f} of {run})")
        for u, row in zip(('smax', 'gap '), out): print(f"    unit {u}: " + " ".join(f"{L:g}:{b}" for L, b in zip(LS, row)))
    if not ratios: continue
    print(f"  gap / largest shortfall: {min(ratios):.2f} to {max(ratios):.2f}; mean price of the line taken over the run's line's, {len(ratios)} nodes:")
    for u, nm in (('s', 'smax'), ('g', 'gap ')): print(f"    unit {nm}: " + " ".join(f"{L:g}:{tot[(u, L)][0]/tot[(u, L)][1]:.2f}" for L in LS))

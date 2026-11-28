#!/usr/bin/env python3
"""e2e_pick.py NODE...: for each fired node (runs/NAME.progress.txt), the line the score sum of exp(5 s / smax) - 1
takes among the lines solved in full, and that line's children still open in the firing, smallest shortfall
first: one line each, "NODE,i:j LINE shortfall S", for line.sh. Nothing for a node where the score takes r31
(the run's line: the run's own tree is the measurement) or whose firing is not finished."""
import sys, os, collections
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
for node in sys.argv[1:]:
    name = node.replace(':', '-').replace(',', '_'); cells = {}
    if not any(l.startswith(name + ' exit 0') for l in open(os.path.join(D, 'runs', 'done.txt'))): continue
    for ln in open(os.path.join(D, 'runs', name + '.progress.txt')):
        t = ln.split()
        if t[0] == 'sb-child': a, b = t[4].split(':'); cells[(int(a), int(b))] = 0.0 if t[12] == '1' else max(float(t[8]) - float(t[10]), 0.0)
    nf = collections.Counter(a for a, b in cells); nl = collections.Counter(b for a, b in cells); full = max(max(nf.values()), max(nl.values()))
    lines = {'r%d' % a: {q: s for q, s in cells.items() if q[0] == a} for a in nf if nf[a] == full}
    lines.update({'c%d' % b: {q: s for q, s in cells.items() if q[1] == b} for b in nl if nl[b] == full})
    smax = max(cells.values()); sc = {l: float(np.expm1(5 * np.array(list(v.values())) / smax).sum()) for l, v in lines.items()}
    took = min(sc, key=sc.get)
    print(f"# {node}: " + ", ".join(f"{l} {sc[l]:.1f} (plain sum {sum(lines[l].values())/smax:.2f}, open {sum(s > 0 for s in lines[l].values())})" for l in sorted(sc, key=sc.get)) + f" -> {took}", file=sys.stderr)
    if took == 'r31': continue
    for (a, b), s in sorted(lines[took].items(), key=lambda x: x[1]):
        if s > 0: print(f"{node},{a}:{b} {took} shortfall {s:.1f}")

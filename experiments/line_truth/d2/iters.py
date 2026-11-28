#!/usr/bin/env python3
"""iters.py SHARDDIR [SUFFIX]: does a longer firing read the lines as their final bounds do? At wil50's node
21:1,45:0, the firing with 150 iterations a child (runs/21-1_45-0.progress.txt) against one with more
(runs/21-1_45-0SUFFIX.progress.txt, default _i300), for r31, c9 and c49: each child's shortfall in both and at
its final bound (the run's tree for r31, the cold solves of kids.sh and roots.sh for the columns), the mean
firing-less-final by line, each line's price from the longer firing's shortfalls as if they were final (the law
in final units less the mean offset of r31, the line the law was fitted on), and what the scores take."""
import sys, os, glob, math
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..'))
import tree
ix, nodes, kids, closed, meta = tree.load(sys.argv[1]); G = lambda r, c: r[ix[c]]
SUF = sys.argv[2] if len(sys.argv) > 2 else '_i300'; NODE = '21:1,45:0'; TAG = '21-1_45-0'
def path(r):
    f = []
    while r is not None and G(r, 'depth') > 0: f.append(G(r, 'fix')); r = nodes.get(G(r, 'parent'))
    return ','.join(reversed(f))
def firing(name):
    cells = {}; cpu = 0.0; its = 0
    for ln in open(os.path.join(D, 'runs', name + '.progress.txt')):
        t = ln.split()
        if t[0] != 'sb-child': continue
        a, b = t[4].split(':'); cells[(int(a), int(b))] = 0.0 if t[12] == '1' else max(float(t[8]) - float(t[10]), 0.0)
        cpu += float(t[16]); its += int(t[14])
    return cells, cpu, its
node = next(r for r in nodes.values() if G(r, 'depth') == 2 and path(r) == NODE)
final = {}
for c in kids.get(G(node, 'id'), []):
    r = nodes[c]; a, b = map(int, G(r, 'fix').split(':')); final[(a, b)] = G(r, 'cutoff') - G(r, 'lb') if G(r, 'outcome') == 'B' else 0.0
for f in glob.glob(os.path.join(D, 'kids', TAG + '_*.nodes.txt')) + glob.glob(os.path.join(D, 'kids', 'roots', TAG + '_*.nodes.txt')):
    t = open(f).readline().split()
    if len(t) < 12: continue
    a, b = map(int, t[2].split(',')[-1].split(':'))
    if a == 31: continue  # r31's final bounds are the run's
    lb = float(t[5]) if t[5] != '-' else float(t[4]); final[(a, b)] = max(float(t[6]) - lb, 0.0) if t[7] == 'B' else 0.0
f1, cpu1, it1 = firing(TAG); f2, cpu2, it2 = firing(TAG + SUF)
LINES = (('r31', lambda q: q[0] == 31), ('c9', lambda q: q[1] == 9), ('c49', lambda q: q[1] == 49))
print(f"{NODE}: the firing at 150 iterations a child ({len(f1)} children, {cpu1/3600:.1f} CPU h, {cpu1/len(f1):.0f} s a child) against {SUF[1:]} ({len(f2)} children, {cpu2/3600:.1f} CPU h, {cpu2/len(f2):.0f} s a child, {it2/len(f2):.0f} iterations)")
print("line   children  open at 150  open longer  open at final   sum s at 150  longer  final   mean (150 - final)  mean (longer - final)  [children open in all three]")
A, K = -0.96, 0.0204  # final_price.py's law in final units
src = {}
for line, sel in LINES:
    q = [c for c in f2 if sel(c) and c in f1 and c in final]
    s1 = [f1[c] for c in q]; s2 = [f2[c] for c in q]; s3 = [final[c] for c in q]; src[line] = (s1, s2, s3)
    both = [(a, b, c) for a, b, c in zip(s1, s2, s3) if a > 0 and b > 0 and c > 0]
    print(f"{line:5s} {len(q):8d} {sum(x > 0 for x in s1):10d} {sum(x > 0 for x in s2):12d} {sum(x > 0 for x in s3):13d} {sum(s1):14.0f} {sum(s2):8.0f} {sum(s3):7.0f}"
          f" {np.mean([a - c for a, b, c in both]):14.1f} {np.mean([b - c for a, b, c in both]):20.1f}   (n {len(both)}, s.d. {np.std([a - c for a, b, c in both]):.1f} and {np.std([b - c for a, b, c in both]):.1f})")
print("\na line's price over r31's, the shortfalls taken as they are (ln h = a + 0.0204 s; a drops out of the ratio):")
for i, nm in enumerate(('at 150', 'longer', 'final')):
    p = {line: sum(math.exp(K * s) for s in src[line][i] if s > 0) for line in src}
    print(f"  {nm:7s}: c9 {p['c9']/p['r31']:.2f}, c49 {p['c49']/p['r31']:.2f}")
print("\nthe scores (sum of (shortfall / largest)^P; lowest wins):")
for P in (1, 2, 4, 8):
    for i, nm in enumerate(('at 150', 'longer', 'final')):
        m = max(max(src[l][i]) for l in src); sc = {l: sum((x / m) ** P for x in src[l][i]) for l in src}
        print(f"  P = {P} {nm:7s}: " + ", ".join(f"{l} {sc[l]:.2f}" for l in sc) + f" -> {min(sc, key=sc.get)}")
other = sorted({('r%d' % a) for (a, b) in f2} | {('c%d' % b) for (a, b) in f2})
print("\nrank correlation of a child's shortfall with its final one (children open at the final bound): " + ", ".join(
    f"{line}: 150 {np.corrcoef(np.argsort(np.argsort(s1)), np.argsort(np.argsort(s3)))[0, 1]:.2f}, longer {np.corrcoef(np.argsort(np.argsort(s2)), np.argsort(np.argsort(s3)))[0, 1]:.2f}"
    for line, (s1, s2, s3) in src.items()))

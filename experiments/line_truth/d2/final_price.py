#!/usr/bin/env python3
"""final_price.py SHARDDIR: the lines r31, c9 and c49 at wil50's node 21:1,45:0, priced from each child's FINAL
bound (its own first solve to the end of the cut phase) instead of the firing's 150-iteration bound.

A firing's shortfall is not where a child's bound ends, and the gap depends on the line (the finding that made
this script). A child's final shortfall comes from: the run's tree for r31's children (cutoff less lb), and for
c9's and c49's the cold solves here (kids.sh: the whole subtree; roots.sh: the first bound only). A cold solve's
final bound is within a few units of the run's (r31's children solved both ways: printed below).

The law, in final units: ln(CPU h under the child in the run) = a + k (final shortfall), over r31's branched
children at the four fired nodes. A line's price is the sum of exp(a + k s) over its open children. Then the
other three nodes, by model: final = firing less the line's offset as measured at this node (by size of the
firing shortfall)."""
import sys, os, glob, math, re
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..'))
import tree
ix, nodes, kids, closed, meta = tree.load(sys.argv[1]); G = lambda r, c: r[ix[c]]
NODE = '21:1,45:0'
def path(r):
    f = []
    while r is not None and G(r, 'depth') > 0: f.append(G(r, 'fix')); r = nodes.get(G(r, 'parent'))
    return ','.join(reversed(f))
by2 = {path(r): r for r in nodes.values() if G(r, 'depth') == 2}
def firing(node):
    cells = {}
    for ln in open(os.path.join(D, 'runs', node.replace(':', '-').replace(',', '_') + '.progress.txt')):
        t = ln.split()
        if t[0] == 'sb-child': a, b = t[4].split(':'); cells[(int(a), int(b))] = 0.0 if t[12] == '1' else max(float(t[8]) - float(t[10]), 0.0)
    return cells
def runline(node):  # r31's children in the run: (a, b) -> (final shortfall, CPU h under it, closed)
    out = {}
    for c in kids.get(G(by2[node], 'id'), []):
        r = nodes[c]; a, b = map(int, G(r, 'fix').split(':'))
        out[(a, b)] = (G(r, 'cutoff') - G(r, 'lb') if G(r, 'outcome') == 'B' else 0.0, (G(r, 'subCpu') or 0) / 3600, G(r, 'id') in closed)
    return out
def first(f):  # a cold solve's first node: (final shortfall, CPU h of that node)
    t = open(f).readline().split()
    if len(t) < 12: return None
    lb = float(t[5]) if t[5] != '-' else float(t[4])
    return (max(float(t[6]) - lb, 0.0) if t[7] == 'B' else 0.0, float(t[-1]) / 3600)
cold = {}
for f in glob.glob(os.path.join(D, 'kids', '*.nodes.txt')) + glob.glob(os.path.join(D, 'kids', 'roots', '*.nodes.txt')):
    node = os.path.basename(f).split('.')[0].replace('-', ':').replace('_', ','); v = first(f)
    if v: cold[node] = v
whole = {}  # the children solved to the end here: CPU h
for ln in open(os.path.join(D, 'kids', 'done.txt')):
    t = ln.split()
    if t[1] == 'exit' and t[2] == '0' and ('_' in t[0]):
        m = re.search(r'Total Time: ([\d.]+)', ln)
        if m: whole[t[0].replace('-', ':').replace('_', ',')] = float(m.group(1)) / 3600
FIRED = [n for n in ('21:0,45:40', '21:10,45:0', '21:1,45:0', '21:20,45:0') if n in by2]
cells = {n: firing(n) for n in FIRED}; run = {n: runline(n) for n in FIRED}
print(f"{meta['run']} as of {meta['generatedAt']}")

# 1. a cold solve's final bound against the run's, r31's children solved both ways
d = [(cold[f"{n},{a}:{b}"][0], run[n][(a, b)][0]) for n in FIRED for (a, b) in run[n] if f"{n},{a}:{b}" in cold and run[n][(a, b)][0] > 0 and cold[f"{n},{a}:{b}"][0] > 0]
if d:
    e = np.array([x - y for x, y in d]); print(f"cold final shortfall less the run's, {len(d)} children of r31: mean {e.mean():+.1f}, s.d. {e.std():.1f}")

# 2. the law in final units, from r31's branched children in the run
X = np.array([v[0] for n in FIRED for v in run[n].values() if v[0] > 0 and v[1] > 0.05]); Y = np.log([v[1] for n in FIRED for v in run[n].values() if v[0] > 0 and v[1] > 0.05])
k, a = np.polyfit(X, Y, 1); res = Y - (a + k * X)
print(f"law from {len(X)} children of r31: ln h = {a:.2f} + {k:.4f} (final shortfall), rms factor {math.exp(res.std()):.2f}, r2 {1 - res.var()/Y.var():.2f}")
price = lambda v: sum(math.exp(a + k * s) for s in v if s > 0)

# 3. at equal final shortfall, do the lines' children cost alike? the children solved to the end here
rows = []
for node, h in whole.items():
    if node not in cold or cold[node][0] <= 0: continue
    f = node.split(',')[-1]; x, y = map(int, f.split(':')); line = 'r31' if x == 31 else 'c%d' % y
    rows.append((line, cold[node][0], h))
if len(rows) > 5:
    xs = np.array([r[1] for r in rows]); ys = np.log([r[2] for r in rows]); kk, aa = np.polyfit(xs, ys, 1); rr = ys - (aa + kk * xs)
    print(f"children solved to the end here with a first bound short of the cutoff: {len(rows)}; ln h = {aa:.2f} + {kk:.4f} (final shortfall), rms factor {math.exp(rr.std()):.2f}; the lines' mean residuals:")
    for g in ('r31', 'c9', 'c49'):
        e = [rr[i] for i, r in enumerate(rows) if r[0] == g]
        if len(e) > 1: print(f"  {g}: x{math.exp(np.mean(e)):.2f} (n {len(e)}, s.e. of ln {np.std(e, ddof=1)/math.sqrt(len(e)):.2f})")

# 4. this node: firing against final, by line; the lines priced both ways
print(f"\n{NODE}: firing shortfall less final shortfall (children open in the firing whose final bound is known and short of the cutoff)")
c = cells[NODE]; fin = {}; off = {}
BINS = ((0, 100), (100, 150), (150, 200), (200, 400))
for line, sel in (('r31', lambda q: q[0] == 31), ('c9', lambda q: q[1] == 9), ('c49', lambda q: q[1] == 49)):
    ch = {q: s for q, s in c.items() if sel(q)}; f = {}
    for q, s in ch.items():
        if s <= 0: f[q] = 0.0
        elif line == 'r31': f[q] = run[NODE][q][0] if q in run[NODE] else None
        else: f[q] = cold[f"{NODE},{q[0]}:{q[1]}"][0] if f"{NODE},{q[0]}:{q[1]}" in cold else None
    fin[line] = (ch, f)
    pairs = [(ch[q], ch[q] - f[q]) for q in ch if ch[q] > 0 and f[q] is not None and f[q] > 0]
    off[line] = [np.mean([d for s, d in pairs if lo <= s < hi]) if any(lo <= s < hi for s, d in pairs) else None for lo, hi in BINS]
    miss = sum(1 for q in ch if f[q] is None); gone = sum(1 for q in ch if ch[q] > 0 and f[q] == 0)
    print(f"  {line}: " + ", ".join(f"{lo}-{hi}: {o:.0f} (n {sum(lo <= s < hi for s, d in pairs)})" for (lo, hi), o in zip(BINS, off[line]) if o is not None)
          + f"; all {np.mean([d for s, d in pairs]):.1f} (n {len(pairs)}, s.d. {np.std([d for s, d in pairs]):.1f}); {gone} open in the firing fathom at their first bound; {miss} not solved yet")
A1, K1 = -3.27, 0.0262  # lines_price.py d2's law in firing units
print("  line   open in the firing  sum firing s  price (firing)  / r31's   open at the final bound  sum final s  price (final)  / r31's   under it in the run")
pf = {}; pn = {}
for line in ('r31', 'c9', 'c49'):
    ch, f = fin[line]; known = [q for q in ch if f[q] is not None]
    # a child not solved yet: its firing shortfall less the line's offset for its size
    def est(q):
        if f[q] is not None: return f[q]
        o = next((o for (lo, hi), o in zip(BINS, off[line]) if lo <= ch[q] < hi and o is not None), None)
        return max(ch[q] - (o if o is not None else 50), 0.0)
    fv = [est(q) for q in ch]; pf[line] = sum(math.exp(A1 + K1 * s) for s in ch.values() if s > 0); pn[line] = price(fv)
for line in ('r31', 'c9', 'c49'):
    ch, f = fin[line]; fv = [f[q] for q in ch if f[q] is not None]; miss = len(ch) - len(fv)
    act = f"{sum(v[1] for v in run[NODE].values()):.0f} h so far" if line == 'r31' else ''
    print(f"  {line:5s} {sum(s > 0 for s in ch.values()):10d} {sum(ch.values()):16.0f} {pf[line]:13.0f} {pf[line]/pf['r31']:10.2f} {sum(s > 0 for s in fv):14d}{'+' + str(miss) + '?' if miss else '':5s} {sum(fv):14.0f} {pn[line]:13.0f} {pn[line]/pn['r31']:10.2f}   {act}")

fvs = {line: [fin[line][1][q] for q in fin[line][0] if fin[line][1][q] is not None] for line in fin}
rk = lambda line, kk: sum(math.exp(kk * s) for s in fvs[line] if s > 0) / sum(math.exp(kk * s) for s in fvs['r31'] if s > 0)
print("  had k been otherwise (final units), price / r31's: " + ", ".join(f"k = {kk:g}: c9 {rk('c9', kk):.2f}, c49 {rk('c49', kk):.2f}" for kk in (0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05)))
print("  largest final shortfalls: " + "; ".join(f"{line}: " + " ".join(f"{s:.0f}" for s in sorted(fvs[line], reverse=True)[:6]) for line in ('r31', 'c9', 'c49')))
for P in (1, 2, 4, 8):
    for nm, src in (('firing', {l: list(fin[l][0].values()) for l in fin}), ('final', fvs)):
        m = max(max(v) for v in src.values()); sc = {l: sum((x / m) ** P for x in v) for l, v in src.items()}
        print(f"  P = {P} on {nm} shortfalls: " + ", ".join(f"{l} {sc[l]:.2f}" for l in sc) + f" -> {min(sc, key=sc.get)}")

# 5. the other fired nodes by model: final = firing less this node's offset for the line and size
print("\nthe four nodes by model (final = firing less the offset measured at 21:1,45:0 for the line and the size): price / r31's")
tot = {'r31': 0.0, 'c9': 0.0, 'c49': 0.0}
for n in FIRED:
    out = []; pr = {}
    for line, sel in (('r31', lambda q: q[0] == 31), ('c9', lambda q: q[1] == 9), ('c49', lambda q: q[1] == 49)):
        v = []
        for q, s in cells[n].items():
            if not sel(q) or s <= 0: continue
            o = next((o for (lo, hi), o in zip(BINS, off[line]) if lo <= s < hi and o is not None), None)
            v.append(max(s - (o if o is not None else 50), 0.0))
        pr[line] = price(v); tot[line] += pr[line]
    took = min(('c9', 'c49'), key=lambda l: sum(s for q, s in cells[n].items() if (q[1] == int(l[1:]))))  # the firing's line: the plain sum
    tot['sb'] = tot.get('sb', 0.0) + pr[took]
    print(f"  {n}: r31 {pr['r31']:.0f} h (in the run so far {sum(v[1] for v in run[n].values()):.0f}), c9 {pr['c9']/pr['r31']:.2f}, c49 {pr['c49']/pr['r31']:.2f}; the firing took {took}")
print(f"  the four: c9 {tot['c9']/tot['r31']:.2f}, c49 {tot['c49']/tot['r31']:.2f}, the firing's line {tot['sb']/tot['r31']:.2f}")

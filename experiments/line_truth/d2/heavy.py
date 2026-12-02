#!/usr/bin/env python3
"""heavy.py SHARDDIR: the four heaviest closed depth-2 nodes of wil50, where the exp arm of solver.sh was stopped
unfinished (Dec 2). What the partial runs hold, and a projection of the rest. A projection, not a measurement.

At each node the run took r31 and closed the node; the exp arm fired, took c9 and had closed some of c9's
children when it was stopped. This reads:
  - the size law at these four nodes in final units, from the run's own r31 children (the cutoff less a child's
    final bound against the CPU under it), scaled to this machine by the measured factor 0.51;
  - c9's closed children here against that law (do they cost what a child of r31 that short costs?);
  - the firing's bound against the final bound for c9's children that were solved (the offset);
  - the rest of c9 priced: an open child by the law at its final shortfall (or what it has spent, if more), an
    unstarted child by the law at its firing shortfall less the offset. The total is set against the run's CPU
    under the node times 0.51.
The trace repeats lines over a resume: a node counts once, by its path."""
import sys, os, math, collections
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..'))
import tree
ix, nodes, kids, closed, meta = tree.load(sys.argv[1]); G = lambda r, c: r[ix[c]]
NODES = ['21:1,45:20', '21:0,45:41', '21:0,45:11', '21:10,45:11']; F = 0.51; CUT = 48816.05
def path(r):
    f = []
    while r is not None and G(r, 'depth') > 0: f.append(G(r, 'fix')); r = nodes.get(G(r, 'parent'))
    return ','.join(reversed(f))
def under(i):
    t = G(nodes[i], 'cpu') or 0.0
    for j in kids.get(i, []): t += under(j)
    return t
by2 = {path(r): r for r in nodes.values() if G(r, 'depth') == 2}
tag = lambda p: p.replace(':', '-').replace(',', '_')
# the law: r31's branched children at the four nodes, final shortfall against run CPU h x 0.51
X = []; Y = []; runtot = {}
for n in NODES:
    r = by2[n]; assert G(r, 'id') in closed and G(r, 'line') == 'r31'
    runtot[n] = under(G(r, 'id')) / 3600
    for j in kids[G(r, 'id')]:
        c = nodes[j]
        if G(c, 'outcome') == 'B': X.append(CUT - G(c, 'lb')); Y.append(math.log(under(j) / 3600 * F))
k, a = np.polyfit(X, Y, 1); res = np.array(Y) - (a + k * np.array(X))
law = lambda s: math.exp(a + k * s)
print(f"the run: {meta['run']} as of {meta['generatedAt']}; machine factor {F}")
print(f"the law here, final units, r31's {len(X)} branched children at the four nodes (shortfalls {min(X):.0f} to {max(X):.0f}):")
print(f"  ln(CPU h on this machine) = {a:.2f} + {k:.4f} s, rms factor {math.exp(res.std()):.2f}\n")
print("node         run x0.51 | exp so far: total, firing+node | c9: children, closed, open, unstarted | closed and branched: CPU h, law, x | offset (n) | rest by law | projected total | / run x0.51")
T = collections.Counter(); allc = []; un = []
for n in NODES:
    rows = {}
    for ln in open(os.path.join(D, 'solver', tag(n) + '.exp.nodes.txt')):
        t = ln.split()
        if t and t[0] == 'node' and len(t) >= 12: rows[t[2]] = t
    fire = {}
    for ln in open(os.path.join(D, 'solver', tag(n) + '.exp.progress.txt')):
        t = ln.split()
        if t and t[0] == 'sb-child' and t[4].endswith(':9'): fire[t[4]] = 0.0 if t[12] == '1' else max(float(t[8]) - float(t[10]), 0.0)
    ch = collections.defaultdict(list)
    for p in rows: ch[p.rsplit(',', 1)[0]].append(p)
    def shut(p):
        t = rows[p]; return t[7] != 'B' or (len(ch[p]) == int(t[10]) and all(shut(q) for q in ch[p]))
    def cpu(p): return float(rows[p][11]) + sum(cpu(q) for q in ch[p])
    root = rows[n]; assert root[9] == 'c9'; nch = int(root[10]); own = float(root[11]) / 3600
    tot = sum(float(t[11]) for t in rows.values()) / 3600
    started = {p.rsplit(',', 1)[1]: p for p in ch[n]}
    off = []; cl_h = cl_law = 0.0; ncl = nop = 0; rest = 0.0
    for f, p in started.items():
        t = rows[p]; s = CUT - float(t[5]) if t[5] != '-' else None
        if s is not None and f in fire and fire[f] > 0: off.append(fire[f] - s)
        h = cpu(p) / 3600
        if shut(p):
            ncl += 1
            if t[7] == 'B': cl_h += h; cl_law += law(s); allc.append((s, h))
        else:
            nop += 1; rest += max(law(s) - h, 0.0)          # what is left of an open child
    o = float(np.mean(off)); nun = 0
    for f, s150 in fire.items():
        if f in started or s150 <= 0: continue
        nun += 1; sh = max(s150 - o, 0.0); rest += law(sh); un.append((sh, law(sh)))
    # the firing left some children fathomed: they are not children of the node
    proj = tot + rest; ref = runtot[n] * F
    print(f"{n:12s} {ref:7.0f}   | {tot:6.1f}, {own:4.2f} | {nch}, {ncl}, {nop}, {nun} | {cl_h:5.1f}, {cl_law:5.1f}, x{cl_h / cl_law:.2f} | {o:4.0f} ({len(off)}) | {rest:6.1f} | {proj:6.1f} | {proj / ref:.2f}")
    T['ref'] += ref; T['tot'] += tot; T['rest'] += rest; T['clh'] += cl_h; T['cll'] += cl_law
print(f"{'all four':12s} {T['ref']:7.0f}   | {T['tot']:6.1f} | closed x{T['clh'] / T['cll']:.2f} | rest {T['rest']:6.1f} | {T['tot'] + T['rest']:6.1f} | {(T['tot'] + T['rest']) / T['ref']:.2f}")
print(f"\nc9's closed branched children here ({len(allc)}): shortfalls {min(s for s, h in allc):.0f} to {max(s for s, h in allc):.0f}; "
      f"measured over the law, by child: median x{float(np.median([h / law(s) for s, h in allc])):.2f}")
big = max(s for s, h in allc)
print(f"the {len(un)} unstarted children: projected final shortfalls {min(s for s, p in un):.0f} to {max(s for s, p in un):.0f}; "
      f"{sum(1 for s, p in un if s > big)} are beyond the largest closed child of c9 ({big:.0f}) and carry {sum(p for s, p in un if s > big):.1f} of the rest's {T['rest']:.1f} CPU h; "
      f"{sum(1 for s, p in un if s > max(X))} are beyond the law's own range ({max(X):.0f})")
print("had the rest cost 1.5 or 2 times its price, the four would total "
      + ", ".join(f"{(T['tot'] + m * T['rest']) / T['ref']:.2f}" for m in (1.5, 2.0)) + " of the run x0.51")

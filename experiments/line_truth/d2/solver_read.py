#!/usr/bin/env python3
"""solver_read.py SHARDDIR: solver.sh's runs read off, finished or not. For each job (solver/TAG.nodes.txt): the
line the node took and what finding it cost (the firing: solver/TAG.sb.txt, none for the control, whose rule
10 costs seconds), each child of the node as closed or still open (a child is closed when every branched node
under it has all its children in the trace), the CPU so far, and for the closed children the same children
solved cold by e2e.sh (the experiment's line) or what the run spent under them (the control's r31). A finished
job's total is the solver's own (solver/done.txt), and is set against what the run spent under the node, its
own solve included, and against the control where there is one. The trace repeats lines over a resume: a
node counts once, by its path."""
import sys, os, glob, collections
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..'))
import tree
ix, nodes, kids, closed, meta = tree.load(sys.argv[1]); G = lambda r, c: r[ix[c]]
def path(r):
    f = []
    while r is not None and G(r, 'depth') > 0: f.append(G(r, 'fix')); r = nodes.get(G(r, 'parent'))
    return ','.join(reversed(f))
def under(i):
    t = G(nodes[i], 'cpu') or 0.0; n = 1
    for j in kids.get(i, []): a, b = under(j); t += a; n += b
    return t, n
run = {path(r): r for r in nodes.values() if 2 <= G(r, 'depth') <= 3}
cold = {}
for ln in open(os.path.join(D, 'e2e', 'done.txt')):
    t = ln.split()
    if 'Time:' in t: cold[t[0]] = float(t[t.index('Time:') + 1])
done = {}
if os.path.exists(os.path.join(D, 'solver', 'done.txt')):
    for ln in open(os.path.join(D, 'solver', 'done.txt')):
        t = ln.split()
        if 'Time:' in t: done[t[0]] = (int(t[2]), float(t[t.index('Time:') + 1]), t[t.index('Nodes:') + 1])
tag_of = lambda p: p.replace(':', '-').replace(',', '_')
print(f"the run: {meta['run']} as of {meta['generatedAt']}")
fin = {}
for f in sorted(glob.glob(os.path.join(D, 'solver', '*.nodes.txt'))):
    tag = os.path.basename(f)[:-len('.nodes.txt')]; arm = tag.rsplit('.', 1)[1]; rows = {}
    for ln in open(f):
        t = ln.split()
        if t and t[0] == 'node' and len(t) >= 12: rows[t[2]] = t
    if not rows: continue
    ch = collections.defaultdict(list)
    for p in rows: ch[p.rsplit(',', 1)[0]].append(p)
    root = min(rows, key=lambda p: p.count(','))
    def shut(p):
        t = rows[p]
        return t[7] != 'B' or (len(ch[p]) == int(t[10]) and all(shut(q) for q in ch[p]))
    def cpu(p): return float(rows[p][11]) + sum(cpu(q) for q in ch[p])
    firing = solves = 0
    sb = os.path.join(D, 'solver', tag + '.sb.txt')
    if os.path.exists(sb):
        for ln in open(sb):
            t = ln.split()
            if t and t[0] == 'sb' and 'CPU' in t: firing = float(t[t.index('CPU') - 1]); solves = int(t[t.index('solves') - 1])
    line = rows[root][9]; nch = int(rows[root][10]); cs = sorted(ch[root]); cl = [q for q in cs if shut(q)]
    here = sum(cpu(q) for q in cl); ref = 0.0; nref = 0
    for q in cl:
        if arm == 'exp' and tag_of(q) in cold: ref += cold[tag_of(q)]; nref += 1
        elif arm == 'ctl' and q in run and G(run[q], 'id') in closed: ref += under(G(run[q], 'id'))[0]; nref += 1
    tot = sum(float(t[11]) for t in rows.values()); r2 = under(G(run[root], 'id'))[0]
    print(f"\n{root} {arm}: took {line} ({nch} children)" + (f", firing {firing/3600:.2f} CPU h ({solves} solves)" if firing else "")
          + f"; the node's own line in the trace {float(rows[root][11])/3600:.2f} CPU h")
    print(f"  children seen {len(cs)} of {nch}, closed {len(cl)}; closed children {here/3600:.2f} CPU h here against {ref/3600:.2f} "
          + ("cold (e2e.sh)" if arm == 'exp' else "in the run") + f" over {nref} of them" + (f" (x{here/ref:.2f})" if ref and nref == len(cl) else ""))
    if tag in done and done[tag][0] == 0:
        fin[(root, arm)] = done[tag][1]
        print(f"  FINISHED: {done[tag][1]/3600:.2f} CPU h, nodes {done[tag][2]}; the run under this node (r31, its own solve in): {r2/3600:.1f} CPU h; ratio {done[tag][1]/r2:.2f}")
    else:
        print(f"  running: {tot/3600:.2f} CPU h in the trace so far, {len(rows)} nodes; the run under this node: {r2/3600:.1f} CPU h")
for (root, arm), t in fin.items():
    if arm == 'exp' and (root, 'ctl') in fin:
        c = fin[(root, 'ctl')]; r2 = under(G(run[root], 'id'))[0]
        print(f"\n{root}: experiment {t/3600:.2f} CPU h against the control's {c/3600:.2f} here = {t/c:.2f}; the control here over the run: {c/r2:.2f}")

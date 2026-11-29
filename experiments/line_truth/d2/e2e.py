#!/usr/bin/env python3
"""e2e.py SHARDDIR: the end-to-end measurement read off. At each node of e2e.sh: what the run spent under the
node's children (all on r31; the node's own solve is left out on both sides), against the children of the line
the exponential score took, solved here to the end from a cold start (e2e/done.txt, the list in
e2e_firing/list.txt). Three ratios: raw; over 0.81, since r31's own children solved cold here cost 0.81 of
what the run spent on them (kids.txt: 6.70 h against 8.24 over 23 children); and that with the whole firing
added (every line it solved, in full, no early stop: the dearest way to have found the line). Also each
child against the law in firing units (ln h = -3.27 + 0.0262 s), which is what priced the line beforehand."""
import sys, os, math, collections
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..'))
import tree
ix, nodes, kids, closed, meta = tree.load(sys.argv[1]); G = lambda r, c: r[ix[c]]
A, K, COLD = -3.27, 0.0262, 0.81
def path(r):
    f = []
    while r is not None and G(r, 'depth') > 0: f.append(G(r, 'fix')); r = nodes.get(G(r, 'parent'))
    return ','.join(reversed(f))
def under(i):
    t = 0.0; n = 0; st = list(kids.get(i, []))
    while st:
        j = st.pop(); t += G(nodes[j], 'cpu') or 0; n += 1; st += kids.get(j, [])
    return t, n
want = collections.OrderedDict()
for ln in open(os.path.join(D, 'e2e_firing', 'list.txt')):
    t = ln.split(); node, child = t[0].rsplit(',', 1); want.setdefault(node, {})[child] = (t[1], float(t[3]))
done = {}
for ln in open(os.path.join(D, 'e2e', 'done.txt')):
    t = ln.split()
    if len(t) < 8 or 'Time:' not in t: continue
    done[t[0]] = (int(t[2]), float(t[t.index('Time:') + 1]), int(t[t.index('Nodes:') + 1]))
by = {path(r): r for r in nodes.values() if G(r, 'depth') == 2}
print(f"the run: {meta['run']} as of {meta['generatedAt']}; here: cold starts under the run's recipe, one core a child")
print("node         run under its children (r31): CPU h  nodes  open  | line  children  done  CPU h here  nodes  law's price  here/law | firing CPU h (children)  | here/run  /0.81  with the firing")
T = [0.0, 0.0, 0.0]; rows = []; alldone = True
for node, ch in want.items():
    r = by[node]; assert G(r, 'id') in closed, node
    run, rn = under(G(r, 'id')); ropen = sum(G(nodes[c], 'outcome') == 'B' for c in kids[G(r, 'id')])
    tag = node.replace(':', '-').replace(',', '_'); fc = 0.0; fn = 0
    for ln in open(os.path.join(D, 'runs', tag + '.progress.txt')):
        t = ln.split()
        if t[0] == 'sb-child': fc += float(t[16]); fn += 1
    got = [(c, done[tag + '_' + c.replace(':', '-')]) for c in ch if tag + '_' + c.replace(':', '-') in done]
    bad = [c for c, d in got if d[0] != 0]
    here = sum(d[1] for c, d in got); hn = sum(d[2] for c, d in got); law = sum(math.exp(A + K * ch[c][1]) for c in ch) * 3600
    line = next(iter(ch.values()))[0]; full = len(got) == len(ch) and not bad; alldone &= full
    tail = f"{here/run:8.2f} {here/run/COLD:6.2f} {(here/COLD + fc)/run:8.2f}" if full else "   (not finished)" + (f" failed: {bad}" if bad else "")
    print(f"{node:12s} {run/3600:28.1f} {rn:6d} {ropen:5d}  | {line:4s} {len(ch):7d} {len(got):6d} {here/3600:10.2f} {hn:6d} {law/3600:10.1f} {here/law if full else float('nan'):9.2f}  | {fc/3600:8.2f} ({fn})          | {tail}")
    if full: T[0] += run; T[1] += here; T[2] += fc
    for c, d in got: rows.append((node, c, ch[c][1], d[1], d[2]))
if T[0]: print(f"{'finished nodes':12s} {T[0]/3600:26.1f} {'':43s} {T[1]/3600:10.2f} {'':38s} {T[2]/3600:8.2f}               | {T[1]/T[0]:8.2f} {T[1]/T[0]/COLD:6.2f} {(T[1]/COLD + T[2])/T[0]:8.2f}")
print("\nthe children solved here, by firing shortfall (CPU h here against the law's price; nodes):")
print("shortfall    children  CPU h here   law    here/law   nodes   largest child (CPU h)")
for lo, hi in ((0, 50), (50, 100), (100, 125), (125, 150), (150, 1e9)):
    q = [x for x in rows if lo <= x[2] < hi]
    if not q: continue
    h = sum(x[3] for x in q) / 3600; l = sum(math.exp(A + K * x[2]) for x in q)
    print(f"{lo:4.0f} to {hi if hi < 1e9 else float('inf'):4.0f} {len(q):8d} {h:10.2f} {l:8.2f} {h/l:8.2f} {sum(x[4] for x in q):8d}   {max(x[3] for x in q)/3600:.2f}")
big = sorted(rows, key=lambda x: -x[3])[:6]
print("the six dearest: " + "; ".join(f"{n},{c} {s:.0f} short, {t/3600:.2f} h (law {math.exp(A + K*s):.2f}), {k} nodes" for n, c, s, t, k in big))
if not alldone: print("\nNOT FINISHED: the totals above cover the finished nodes only")

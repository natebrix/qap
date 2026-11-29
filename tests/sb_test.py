#!/usr/bin/env python3
"""Check DNN strong branching (sb.*, latest/bnb.C).

  python3 tests/sb_test.py [--solver PATH] [--jobs 4]

For each case (an instance, its optimum as the upper bound, a params file with sb.depths):
 * the run ends on the optimum and its statistics have the strong-branching line and table;
 * QAP_SB_TRACE has one line per strong-branching node, and its solves and iterations add up
   to the statistics';
 * a second run over the first's QAP_SB_PROGRESS file solves no child again and has the same tree;
 * a state file is version 10 once strong branching chose a line and version 9 otherwise;
 * with dnn.retry = 1 and no failed child solve (none ends below QPB's bound for the child) the
   tree and the child solves are the same;
 * bench/parallel.py's totals (state version 10: the strong-branching counts by level) equal
   the serial run's;
 * with sb.exp = 0 the tree and the lines are the power's; with sb.exp = 5 the run ends on the optimum
   and sb.early changes neither a line nor the tree;
 * with sb.gap out of reach the tree is the tree without sb.depths.
And a value the solver cannot use (depths the DNN bound does not cover, a bad sb.gap, sb.gap
alone, a bad sb.power, a bad sb.exp) stops it with exit code 2.
"""

import argparse
import os
import re
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAR = os.path.join(ROOT, "bench", "parallel.py")
CASES = [  # instance, optimum, params file
    ("tai15b", 51765268, "sb_root.par"),
    ("nug18", 1930, "sb.par"),
]
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")


def solve(solver, par, ub, name, env=(), extra=()):
    r = subprocess.run([solver, "-p", par, "-u", str(ub)] + list(extra) + [os.path.join(ROOT, "qaplib", name + ".dat")],
                       cwd=os.path.dirname(solver), capture_output=True, text=True, env=dict(ENV, **dict(env)))
    return r.returncode, r.stdout + r.stderr


def nodes(text):
    m = re.search(r"Nodes:\s*(\d+)\s*/\s*(\d+)\s*/\s*(\d+)", text)
    return tuple(int(x) for x in m.groups()) if m else None


def sb_line(text):
    """(nodes, child solves, iterations) of the statistics' strong-branching line, or None"""
    m = re.search(r"strong branch: (\d+) nodes, (\d+) child solves, (\d+) iterations", text)
    return tuple(int(x) for x in m.groups()) if m else None


def sb_table(text):
    """the strong-branching table's rows as (level, nodes, solves, iterations)"""
    m = re.search(r"Strong branching by level:\n.*?\n((?:\s*\d+\s.*\n)+)", text)
    return [tuple(int(x) for x in l.split()[:4]) for l in m.group(1).splitlines()] if m else None


def variant(par, tmp, name, drop=(), add=()):
    """a copy of a params file without the keys in drop and with the lines in add"""
    lines = [l for l in open(par).read().splitlines() if l.split("=")[0].strip() not in drop]
    path = os.path.join(tmp, name)
    with open(path, "w") as f:
        f.write("\n".join(lines + list(add)) + "\n")
    return path


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--solver", default=os.path.join(ROOT, "latest", "bnbdrv"))
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    solver = os.path.abspath(args.solver)
    tmp = tempfile.mkdtemp(prefix="qap-sb-")
    fails = 0

    def check(ok, what):
        nonlocal fails
        fails += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {what}")

    for name, opt, parname in CASES:
        par = os.path.join(ROOT, "tests", "par", parname)
        trace, prog = os.path.join(tmp, name + ".sb.txt"), os.path.join(tmp, name + ".progress.txt")
        rc, out = solve(solver, par, opt, name, {"QAP_SB_TRACE": trace, "QAP_SB_PROGRESS": prog})
        n1, s1, t1 = nodes(out), sb_line(out), sb_table(out)
        best = re.findall(r"New objective value:\s*(\S+)", out)
        check(rc == 0 and n1 is not None and s1 is not None and s1[0] > 0 and s1[1] > 0 and (not best or float(best[-1]) == opt),
              f"{name} {parname}: nodes {n1}, strong branching {s1}")
        check(t1 is not None and tuple(sum(r[k] for r in t1) for k in (1, 2, 3)) == s1,
              f"{name}: the table by level adds up to the line: {t1}")
        tl = [l for l in open(trace)] if os.path.exists(trace) else []
        got = (len(tl), sum(int(re.search(r"\| (\d+) solves", l).group(1)) for l in tl),
               sum(int(re.search(r"(\d+) iterations", l).group(1)) for l in tl))
        check(got == s1, f"{name}: QAP_SB_TRACE has a line per node, {got[1]} solves and {got[2]} iterations")
        nprog = sum(1 for l in open(prog)) if os.path.exists(prog) else 0
        check(nprog == s1[1], f"{name}: QAP_SB_PROGRESS has a line per child solve ({nprog})")

        # again over the progress file: nothing solved twice, the same tree
        trace2 = os.path.join(tmp, name + ".sb2.txt")
        rc, out = solve(solver, par, opt, name, {"QAP_SB_TRACE": trace2, "QAP_SB_PROGRESS": prog})
        n2, s2 = nodes(out), sb_line(out)
        reused = sum(int(re.search(r"(\d+) reused", l).group(1)) for l in open(trace2)) if os.path.exists(trace2) else -1
        lines = lambda path: [re.search(r"chose (\S+)", l).group(1) for l in open(path)]
        check(rc == 0 and n2 == n1 and s2 is not None and s2[0] == s1[0] and s2[1] == 0 and reused == s1[1]
              and lines(trace) == lines(trace2),
              f"{name} over its progress file: nodes {n2}, strong branching {s2}, {reused} children reused, the same lines")

        # bench/parallel.py: the summed statistics equal the serial run's
        r = subprocess.run([sys.executable, PAR, os.path.join(ROOT, "qaplib", name + ".dat"), "--solver", solver,
                            "--jobs", str(args.jobs), "--ub", str(opt), "--params", par],
                           capture_output=True, text=True, env=ENV)
        q = r.stdout
        check(r.returncode == 0 and nodes(q) == n1 and sb_line(q) == s1 and sb_table(q) == t1,
              f"{name} bench/parallel.py: nodes {nodes(q)}, strong branching {sb_line(q)}, table {'equal' if sb_table(q) == t1 else sb_table(q)}")

        # a gap no node has: the tree without strong branching
        off = variant(par, tmp, name + ".off.par", drop=("sb.depths", "sb.all", "sb.k", "sb.iters"))
        gated = variant(par, tmp, name + ".gated.par", add=("sb.gap = 0:1e9",))
        (rc0, o0), (rc1, o1) = solve(solver, off, opt, name), solve(solver, gated, opt, name)
        check(rc0 == 0 and rc1 == 0 and nodes(o0) == nodes(o1) and sb_line(o1) is None and sb_line(o0) is None,
              f"{name} with sb.gap out of reach: nodes {nodes(o1)}, without sb.depths {nodes(o0)}")

        # a state file is version 10 only once strong branching chose a line: 9 without it
        heads = []
        for label, pf in (("on", par), ("gated", gated), ("off", off)):
            st = os.path.join(tmp, f"{name}.{label}.state")
            solve(solver, pf, opt, name, extra=("-d", "1", "-o", st))
            text = open(st).read() if os.path.exists(st) else ""
            heads.append((text.split("\n")[0], "sb_n_level" in text))
        check(heads == [("QAP-STATE 10", True), ("QAP-STATE 9", False), ("QAP-STATE 9", False)],
              f"{name} state files with strong branching, gated off, without: {heads}")

        # dnn.retry = 1: a child solve that ends below QPB's bound for it is solved again, and the count says
        # so; none does in these cases (a child short of converged is not a failure), so the same tree
        failed1 = sum(int(re.search(r"(\d+) failed", l).group(1)) for l in tl)
        rc3, o3 = solve(solver, variant(par, tmp, name + ".retry.par", add=("dnn.retry = 1",)), opt, name,
                        {"QAP_SB_TRACE": os.path.join(tmp, name + ".sb3.txt")})
        t3 = open(os.path.join(tmp, name + ".sb3.txt")).read().splitlines() if rc3 == 0 else []
        retried = sum(int(re.search(r"(\d+) retried", l).group(1)) for l in t3)
        s3 = sb_line(o3)
        check(rc3 == 0 and s3 is not None and retried >= failed1 * (len(t3) > 0) and (retried > 0 or nodes(o3) == n1)
              and (retried > 0 or s3 == s1) and s3[1] - retried == sum(int(re.search(r"\| (\d+) solves", l).group(1)) for l in t3) - retried
              and all(" 0 retried," in l for l in tl),
              f"{name} with dnn.retry = 1: nodes {nodes(o3)}, strong branching {s3}, {failed1} children failed without it, {retried} retried with it")

        # sb.early: a losing line is left early; the same lines, the same tree, no more child solves
        for mode in (1, 2):
            tre = os.path.join(tmp, f"{name}.early{mode}.txt")
            rce, oe = solve(solver, variant(par, tmp, f"{name}.early{mode}.par", add=(f"sb.early = {mode}",)), opt, name,
                            {"QAP_SB_TRACE": tre})
            se = sb_line(oe)
            cut = sum(l.count(":>") for l in open(tre)) if os.path.exists(tre) else -1
            check(rce == 0 and nodes(oe) == n1 and se is not None and se[0] == s1[0] and se[1] <= s1[1]
                  and (cut == 0) == (se[1] == s1[1]) and lines(tre) == lines(trace),
                  f"{name} with sb.early = {mode}: nodes {nodes(oe)}, strong branching {se} ({s1[1]} child solves without it), "
                  f"{cut} lines left early, the same lines")

        # sb.exp: the exponential score. 0 is the power (the same tree and lines); with L = 5 the run ends on the
        # optimum, and sb.early leaves lines early without changing a line or the tree
        trx0 = os.path.join(tmp, name + ".exp0.txt")
        rcx0, ox0 = solve(solver, variant(par, tmp, name + ".exp0.par", add=("sb.exp = 0",)), opt, name, {"QAP_SB_TRACE": trx0})
        check(rcx0 == 0 and nodes(ox0) == n1 and sb_line(ox0) == s1 and lines(trx0) == lines(trace),
              f"{name} with sb.exp = 0: nodes {nodes(ox0)}, the power's lines")
        trx = os.path.join(tmp, name + ".exp.txt")
        rcx, ox = solve(solver, variant(par, tmp, name + ".exp.par", add=("sb.exp = 5",)), opt, name, {"QAP_SB_TRACE": trx})
        trxe = os.path.join(tmp, name + ".expe.txt")
        rcxe, oxe = solve(solver, variant(par, tmp, name + ".expe.par", add=("sb.exp = 5", "sb.early = 1")), opt, name,
                          {"QAP_SB_TRACE": trxe})
        sx, sxe = sb_line(ox), sb_line(oxe)
        check(rcx == 0 and rcxe == 0 and sx is not None and sxe is not None and nodes(oxe) == nodes(ox) and sxe[0] == sx[0]
              and sxe[1] <= sx[1] and lines(trxe) == lines(trx),
              f"{name} with sb.exp = 5: nodes {nodes(ox)}, strong branching {sx}; with sb.early = 1 {sxe}, the same lines"
              f" ({sum(a != b for a, b in zip(lines(trx), lines(trace)))} of {len(lines(trace))} nodes take another line than the power's)")

        # sb.reuse: a child strong branching fathomed is not created; the optimum is proven on no more nodes
        trr = os.path.join(tmp, name + ".reuse.txt")
        rcr, orr = solve(solver, variant(par, tmp, name + ".reuse.par", add=("sb.reuse = 1", "sb.early = 1")), opt, name,
                         {"QAP_SB_TRACE": trr})
        nr = nodes(orr)
        handed = [re.search(r"reuse (\d+) children, (\d+) fathomed", l) for l in open(trr)] if os.path.exists(trr) else [None]
        bestr = re.findall(r"New objective value:\s*(\S+)", orr)
        check(rcr == 0 and nr is not None and all(handed) and nr[0] <= n1[0] and (not bestr or float(bestr[-1]) == opt)
              and (sum(int(h.group(2)) for h in handed) == 0 or nr[0] < n1[0]),
              f"{name} with sb.reuse = 1 and sb.early = 1: nodes {nr} ({n1} without), "
              f"{sum(int(h.group(1)) for h in handed if h)} children handed on, {sum(int(h.group(2)) for h in handed if h)} of them fathomed")

    # values the solver refuses
    par = os.path.join(ROOT, "tests", "par", "sb.par")
    for what, kw in (("sb.depths above dnn.depths", dict(drop=("sb.depths",), add=("sb.depths = 0:2",))),
                     ("sb.depths below dnn.depths", dict(drop=("sb.depths",), add=("sb.depths = 1:9",))),
                     ("sb.depths without dnn.warm", dict(drop=("dnn.warm",))),
                     ("a bad sb.gap", dict(add=("sb.gap = 2:x",))),
                     ("sb.gap with decreasing depths", dict(add=("sb.gap = 2:0.1,1:0.2",))),
                     ("sb.gap without sb.depths", dict(drop=("sb.depths",), add=("sb.gap = 1:0.1",))),
                     ("a bad sb.power", dict(add=("sb.power = 0:x",))),
                     ("a bad sb.exp", dict(add=("sb.exp = 1:-2",))),
                     ("sb.power starting below sb.depths", dict(add=("sb.power = 2:8",)))):
        rc, out = solve(solver, variant(par, tmp, "bad.par", **kw), 1930, "nug18")
        check(rc == 2 and "sb." in out, f"{what}: exit code {rc}")

    print(f"\n{'all strong-branching checks passed' if not fails else f'{fails} strong-branching check(s) FAILED'}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())

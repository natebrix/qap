# line_truth: what a branching line costs, read from wil50's own tree

Nov 27 to Dec 2, cloud container (4 cores), session branch `claude/cool-babbage-ilnogj`. The question: at the
nodes that carry wil50's work, is the line the run branches on the cheapest one, and can a strong-branching
firing find a cheaper one? The evidence is the published tree of the live run `wil50-261126` (qap
`coord/tree.py`, fetched through the site's proxy by `fetch_tree.py`, never from the bucket) and firings and
solves run here at its nodes. Closed Dec 2; the sections below are the record in the order the work was done,
and where an earlier section's figure was later corrected the section says so.

**The result.** At depth 2 of wil50 the run branches on row 31 at every node (rule 10: every line, an
exponential score on the children's QPB bounds; all 221 branched depth-2 nodes in the tree of Nov 30).
**Column 9 is the cheaper line: a node solved under c9 costs about 0.6 of the same node under r31.** A DNN
strong-branching firing with an exponential score (`sb.exp`) takes c9 at every node tried; the firing's plain
sum and rule 10 do not. No whole run was made with it, and no node of the size that carries the run was
solved under c9 to the end.

What stands behind that, strongest first ([m] measured, [model] priced by the size law):

1. **Four nodes solved both ways to the end: 0.72 with the firing, 0.59 without.** Four closed depth-2 nodes
   (31 to 44 CPU h each in the run), each solved twice inside the solver by one binary on this machine: with
   a depth-2 firing and the exponential score (`sb.exp = 2:5`, `sb.early = 2`, `sb.reuse = 1`), and under the
   run's own recipe. The firing took c9 at all four. The node cost 0.56 to 0.89 of the control (55.5 CPU h
   against 76.6 over the four); c9's children alone cost 0.59 of r31's (0.44 to 0.76); the firing, 2.1 to 3.4
   CPU h a node, gives back the rest. [m]
2. **Four heavier nodes, stopped part-way: 0.55 projected, 0.6 the fair reading.** At the four heaviest closed
   nodes (156 to 296 CPU h each in the run) the same firing took c9 at all four. The runs were stopped on
   Dec 2 at 24 to 27 CPU h each with 15 to 19 of c9's 33 to 40 children closed. Those closed children cost
   1.13 times what the size law, fitted on r31's own children at these nodes, gives for children that short.
   Pricing the rest by that law puts the four nodes at 0.55 of r31 (0.51 to 0.60 by node), 0.59 if the rest
   also costs 1.13 times its price; 43% of the projected total is measured. [m for the closed children;
   model for the rest]
3. **The score that finds it.** The sum over a line's children of exp(L x shortfall / the node's gap) - 1,
   the size law's own shape. With L from 4.5 to 8 it takes the cheapest-priced line at all 24 wil50 and
   sko42 nodes fired offline, and with L = 5 it took c9 at all eight nodes fired inside the solver. The
   firing's plain sum takes c49 at most wil50 nodes, a line worth 0.83 to 0.90 of r31: after 150 iterations
   and no cut phase a child's bound is further from its final bound on some lines than on others (43 to 61
   units for r31's children, 42 to 47 for c9's, 25 to 33 for c49's), which flatters c49. Twice the
   iterations does not mend the plain sum. The constant was chosen on 23 nodes; the eight fired inside the
   solver were not among them.
   [m; prices: model]
4. **Rule 10 cannot find c9 at any constant, and does shortlist it.** On rule 10's own cells (the children's
   QPB bounds) r31 is first of 96 lines at every constant from 1 to 256; c9 is 3rd or 4th at the constants up
   to 32, beside c40. Within a line the QPB and DNN shortfalls rank the children alike; across lines they
   disagree, so the better line needs the DNN bound. [m]
5. **At sko42 there is nothing to gain at depth 2.** At the eight heaviest depth-2 nodes of `sko42-261124`
   rule 10's line is the cheapest by price or within 9% of it. [model]
6. **Where the run's work is.** In the tree of Nov 30 the 221 branched depth-2 nodes hold 24,400 CPU h:
   3,360 under the 197 closed (median 1.8), 21,000 under the 24 still open (the ten heaviest 900 to 2,400
   each). A firing is 1.7 to 3.4 CPU h on this machine: a third of the gain at a 35-hour node, 2 to 7% of
   the projected total at the heavier four, and a loss at the median node, which is worth about 1 CPU h here. A run with a
   depth-2 firing needs the gap gate (`sb.gap`) to keep it off the light nodes; where to set it was not
   worked out.
7. **In the solver.** `sb.exp` is on cognac (81f514db, Nov 29), off by default; no recipe sets it. It is
   hashed only when set, so the settings hashes of the wil50, sko42 and sko49 recipes are unchanged.

**Figures that were wrong along the way.** The first price for the firing's own line, 0.57, took the firing's
shortfalls at face value (0.77 by the measured offsets; c9 alone 0.52). The first end-to-end figure, 0.42
(0.48 with the firing), set c9's children solved here against what the run spent on its machines, corrected
by a factor of 0.81 taken from 23 children at another node; the controls put that factor at **0.51** (0.50
to 0.53, same trees): this container does the run's work in about half the run's CPU seconds. The figures
above replace both.

**On method.** The heavy-node runs needed two to five days each on one core, in a container that restarted
four times and sleeps when idle; they were stopped unfinished. Runs of that length were not a useful
experiment here. What they were meant to show was readable sooner and for less: once a third to a half of
a line's children are closed, the rest can be priced by the law fitted at the node itself and checked
against the closed ones (`d2/heavy.py`), and the price needs no control at that size.

## The pieces

| file | what it does |
|---|---|
| `fetch_tree.py RUN OUTDIR` | a public `--trace` run's tree, shard by shard, through the site's proxy (resumable: use a new directory for a fresh copy) |
| `tree.py` | the shards as one table; which subtrees are closed |
| `where.py`, `where.txt` | the size law by depth (ln of the CPU under a node against its shortfall), and what a gate on the shortfall would fire on |
| `first_look.py`, `first_look.txt` | depth-1 firings (`../wil50_sb`) against the run: a child's 150-iteration shortfall against the work under it |
| `score_forms.py`, `score_forms.txt` | which function of the children's shortfalls orders nodes by work (plain sum, powers, exp, largest) |
| `truth_powers.py`, `truth_powers.txt` | the same forms at the six tho30/tho40 nodes where every line's subtree was solved |
| `lines_price.py SHARDDIR d1\|d2`, `lines_price_d1.txt`, `lines_price_d2.txt` | every line a firing solved in full, priced by the law fitted on the run's own line |
| `price_check.py`, `price_check.txt` | that pricing at the truth nodes: fitted on one line, does it predict the others? |
| `line_effect.py`, `line_effect.txt` | in the live tree, does the work at equal shortfall depend on the line a child came from? |
| `d2/run.sh NODE`, `d2/par/d2.par`, `d2/runs/` | the depth-2 firings (9 lines x 48 children, 150 iterations, no early exit; 5.9 CPU h each) |
| `d2/price.py`, `d2/price.txt` | the same lines priced from the tree's first-solve shortfalls (an earlier form; kept for the 10-unit offset below) |
| `d2/kids.sh`, `d2/kids.py`, `d2/kids.txt`, `d2/kids/` | children of c9, c49 and r31 at 21:1,45:0 solved to the end from a cold start: the direct check |
| `d2/roots.sh`, `d2/kids/roots/` | the first bound only (QPB, DNN, cut phase) of the columns' other children there |
| `d2/final_price.py`, `d2/final_price.txt` | the three lines priced from final bounds; the firing's offset by line; the scores' choices |
| `d2/more.sh` | the queue after the first list (first bounds, more r31 controls, a 300-iteration firing) |
| `d2/par/d2_i300_k1.par`, `d2/iters.py`, `d2/iters.txt` | the 300-iteration firing at 21:1,45:0 against the 150-iteration one and the final bounds |
| `s42/run.sh`, `s42/chain.sh`, `s42/par/d2.par`, `s42/runs/`, `lines_price_s42.txt` | the same firings at sko42-261124's eight heaviest depth-2 nodes, priced against that run's closed tree |
| `truth_powers.py`, `truth_powers.txt` | the score forms at the six truth nodes of tho30 and tho40 |
| `score_norm.py`, `score_norm.txt` | the exponential score with two units, the node's largest shortfall and the node's gap, at every firing |
| `d2/e2e.sh`, `d2/par/d2_k1.par`, `d2/e2e_pick.py`, `d2/e2e_firing/` | the end-to-end measurement: firings at four closed depth-2 nodes (c9, c49, r31 and the top row and column), the line the exponential score takes, the list of its open children |
| `d2/line.sh`, `d2/e2e/` | those children solved to the end under the run's recipe, resumable (`done.txt`: a line a child) |
| `d2/e2e.py SHARDDIR`, `d2/e2e.txt` | the comparison with what the run spent under r31 at the same nodes |
| `d2/solver.sh`, `d2/par/solver_exp.par`, `d2/solver/` | one solver process from each of those nodes to the end with `sb.exp = 2:5`, `sb.early` and `sb.reuse` at depth 2 (exp), and with the live recipe as the control (ctl); then exp at the four heaviest closed nodes, stopped unfinished Dec 2 (their traces are here; the states, 95 to 140 MB each, are not kept) |
| `d2/solver_read.py SHARDDIR`, `d2/solver.txt` | those runs read off: the line, the firing, the children, the totals, exp against ctl and ctl against the run |
| `d2/heavy.py SHARDDIR`, `d2/heavy.txt` | the four stopped runs: the law at those nodes from r31's children in the run, c9's closed children against it, the rest priced, the projected totals |
| `d2/la.py`, `d2/la.txt`, `d2/la/` | rule 10's own cells at the four nodes (`QAP_LA_TRACE`): the line each constant takes, and QPB against DNN shortfalls by line |

## The size law, and the price of a line

Under a node of this tree the work grows exponentially in the node's shortfall (cutoff less its bound): among
branched nodes at depth 2, ln(CPU h) = a + 0.025 s, a factor 12 per 100 units, R2 0.97 (`where.txt`); the slope
falls with depth (0.021 at depth 3, 0.017 at depth 6). A firing gives each child of each candidate line a
shortfall after 150 iterations. Where the run took one of those lines, its children have both a firing
shortfall and a subtree in the run, so the law can be fitted in the firing's own units: over r31's 178 children
at the four nodes, ln h = -3.27 + 0.0262 s, rms factor 1.82 per child, R2 0.86 (tree of Nov 28, 12:00 AM PT).
A line's price is the sum over its open children of exp(a + k s).

A firing's shortfall is not the run's: for the same child it reads 11 units below the shortfall after the run's
first DNN solve (rms 12; `d2/price.txt`), and 28 to 49 above the node's final one. Price lines from one source.

## Depth 2: the four heaviest nodes, priced from the firing

Superseded for c49 by the next section: these prices take the firing's shortfalls at face value.

All four are under root r21 and r45; bounds 48,489 to 48,521 against the cutoff 48,816.05 (shortfalls 295 to
327, relative gap 0.11 to 0.12). `lines_price_d2.txt`:

| node | the run's r31: price, CPU h under it so far (subtrees open) | the firing's line (plain sum): price / r31's | the cheapest line: price / r31's |
|---|---|---|---|
| 21:0,45:40 | 466 h, 547 h (37 of 48) | c9: 0.47 | c9: 0.47 |
| 21:10,45:0 | 896 h, 449 h (37 of 43) | c49: 0.60 | c9: 0.50 |
| 21:1,45:0 | 353 h, 362 h (32 of 48) | c49: 0.64 | c9: 0.48 |
| 21:20,45:0 | 626 h, 1,093 h (34 of 48) | c49: 0.57 | c9: 0.49 |
| the four | 2,340 h, 2,452 h | **0.57** | **0.49** |

- r31 is the line with the most left to do by the plain sum at every node (sum of shortfalls 8,072 to 9,787
  against 5,039 to 7,225 for c9 and c49) though its largest child is among the smallest of any line's. Its marginal
  score is the lowest of the nine (0.06 against 0.13 to 0.26): rule 9's shortlist would not hold it. [m]
- Rows r25, r26, r0 price at 0.63 to 0.98 of r31; r13 above it at every node (1.18 to 1.27), c20
  level with it (0.96, 1.05). Six or seven of the
  other eight lines are cheaper than the run's.
- Powers 1 and 2 take c49 at three nodes and c9 at one; powers 4 and 8 take c9 at all four. Here the
  tail-weighted scores choose the cheaper line (0.49 against 0.57); at the truth nodes powers above 2 lose
  (`truth_powers.txt`). Not settled; the gain is in firing at all.
- The slope is the soft spot: open subtrees are still growing and the heaviest are the most open, so k may be
  too small, and a larger k weighs a line's largest child more. The firing's line against r31 had k been
  otherwise: 0.56 at k = 0.015, 0.55 at 0.02, 0.59 at 0.03, 0.66 at 0.04, 0.77 at 0.05, 1.09 at 0.07. The
  cheapest line (c9) stays at 0.46 to 0.62 up to 0.05. No fit in this tree gives a slope above 0.03.

## The firing's bound is not the final bound, and the gap depends on the line

**Children solved to the end** (`d2/kids.txt`). At 21:1,45:0, 41 children were solved from a cold start under
the live run's recipe, one process each: the 23 of c9 and 11 of c49 the firing left 40 to 145 short, and 7 of
r31 as a control (the run solved those too). None hit the 4 h cap; 19.2 CPU h in all. Then 16 more children
of r31 at the four nodes (`d2/kids/list2.txt`, 3.9 CPU h), to firm up the control. [m]

| line | children | CPU h here | the firing-unit law's price | here / law |
|---|---|---|---|---|
| c9 | 23 | 13.5 | 14.5 | 0.93 |
| c49 | 11 | 2.9 | 3.1 | 0.94 |
| r31 (control, the four nodes) | 23 | 6.7 | 10.7 | 0.63 |

The columns' children cost what the law said, but r31's cost less than the law (which was fitted on larger
children of r31; a cold start here costs what the run's warm subtree did, x0.96 over the 23), so at equal
firing shortfall a child of a column costs x1.22 what a child of r31 does (s.e. of the log 0.11; x1.29 against
the 9 controls at this node alone). The reason is in the bounds, not the subtrees. Against a child's own final
shortfall (its first solve to the end of the cut phase) the lines cost alike: r31 x1.04 (13 children), c9
x1.11 (13), c49 x0.72 (6) around one fit, ln h = -2.04 + 0.0225 s, rms factor 1.35. What differs is how far
the firing's reading is from that final bound.

**First bounds of the rest** (`d2/roots.sh`). The other 45 children of c9 and c49 had their first bound alone
solved (431 CPU s each on average, against 52 for a child in the firing); r31's final bounds are in the run's
tree, and a cold solve's final shortfall is 5 units above the run's (14 children, s.d. 3). Firing shortfall
less final shortfall, by the size of the firing shortfall (`d2/final_price.txt`): [m]

| line | under 100 | 100 to 150 | 150 to 200 | 200 and over | fathom at their first bound |
|---|---|---|---|---|---|
| r31 | 61 (2) | 61 (7) | 54 (11) | 43 (22) | 5 of 47 |
| c9 | 45 (8) | 47 (11) | 46 (10) | 42 (7) | 8 of 44 |
| c49 | 32 (9) | 33 (5) | 28 (8) | 25 (10) | 3 of 35 |

**The three lines priced from final bounds.** The law in final units, from r31's 167 branched children at the
four nodes: ln h = -0.96 + 0.0204 s, rms factor 1.82.

| line | open in the firing, sum of shortfalls, price / r31's | open at the final bound, sum, largest | price, / r31's |
|---|---|---|---|
| r31 | 47, 8,072, 1.00 | 42, 5,812, 217 | 420 h (362 h under it in the run so far, 32 of 48 open), 1.00 |
| c9 | 44, 5,727, 0.48 | 36, 3,751, 215 | 220 h, **0.52** |
| c49 | 35, 5,039, 0.64 | 32, 4,041, 247 | 380 h, **0.90** |

- Had the slope been otherwise, c9 / r31: 0.64 at k = 0.01, 0.57 at 0.015, 0.53 at 0.02, 0.50 at 0.025, 0.49
  at 0.03 and 0.05. c49 / r31: 0.75, 0.81, 0.90, 1.02, 1.18, and 2.30 at 0.05. c49 has fewer open children
  than r31 but the two largest of any (247 and 246 short); its price is its tail.
- What a score takes among the three: on the firing's shortfalls the plain sum and the square take c49 (the
  square by 2%: 12.90 against 13.20), the 4th and 8th powers c9. On final shortfalls every power takes c9.
- The other three nodes by model (final = firing less the offset above for the line and size): c9 0.49, 0.54,
  0.53; c49 0.77, 0.84, 0.81. Over the four: c9 0.52, c49 0.83, the firing's own line (c9 once, c49 three
  times) **0.77**. [model]

## A longer firing

`d2/iters.txt`. The firing at 21:1,45:0 again with `sb.iters = 300` over r31, c9, c49 and r25 (188 children,
278 iterations and 95 CPU s a child against 51 s; 5.0 CPU h). Firing shortfall less final shortfall, children
open in all three readings: [m]

| line | at 150 | at 300 | children |
|---|---|---|---|
| r31 | 49.9 | 35.6 | 42 |
| c9 | 45.3 | 32.5 | 36 |
| c49 | 28.9 | 21.3 | 32 |

Each line moves about 30% of the way to its final bound, so the difference between the lines shrinks by the
same 30% and no more. The plain sum still takes c49 (18.30 against c9's 19.88); the square now takes c9, as
the 4th and 8th powers did at 150. Priced with the shortfalls as they are, c49 is 0.61 of r31 at 150, 0.69 at
300 and 0.90 at the final bounds; c9 is 0.51, 0.52, 0.52. A child's rank within its line is already right at
150 (rank correlation with the final shortfall 0.96 to 0.99). So iterations buy little here: the reading that
matters comes with the cut phase or much later in the solve, and the score has to carry the difference.

## sko42: rule 10's lines are already the cheap ones

`lines_price_s42.txt`. The same firing (nine or so lines, 304 to 340 children, 150 iterations, c35 and c6
added) at the eight heaviest depth-2 nodes of `sko42-261124`, which is closed: 132 CPU h under them in the run.
A firing cost 1.7 to 2.0 CPU h (14.2 in all), 11% of the work under the nodes. The law on the run's own lines
(170 children): ln h = -4.56 + 0.0412 s, rms factor 1.41, r2 0.92. [m; prices: model]

| node | CPU h under it | the run's line | the firing's line (plain sum), price / the run's | cheapest line by price |
|---|---|---|---|---|
| 22:0,40:41 | 46 | c35 | c6, 0.98 | c6, 0.98 |
| 22:0,24:41 | 19 | c35 | c6, 1.03 | c35 |
| 22:0,10:41 | 13 | c6 | c6, 1.00 | c35, 0.96 |
| 22:1,21:0 | 12 | c6 | c41, 1.14 | c35, 0.92 |
| 22:7,21:0 | 11 | c35 | c41, 1.22 | c35 |
| 22:0,28:41 | 10 | c35 | c6, 1.04 | c35 |
| 22:7,15:0 | 10 | c35 | c41, 1.19 | c6, 0.98 |
| 22:1,15:0 | 10 | c6 | c41, 1.17 | c35, 0.91 |

Over the eight, price over the run's lines': plain sum 1.07, square 1.03, cube 0.98, 4th power 0.97, 8th 1.01;
the cheapest line at each node 0.97. Rule 10 came to depth 2 from sko42 (`../branching_lab/ucheap`) and it is
right there; it is at wil50 that it is not. These prices are in firing units and were not checked against final
bounds as wil50's were.

## One score form for all of it

The size law says a child's subtree grows as exp(k s), so a line's work is the sum of that and the natural
score is the same sum. With the node's largest shortfall as the unit, score = sum over children of
exp(L s / smax) - 1 (a fathomed child adds nothing). Where each form's line lands: [truth nodes: m; the rest:
price, firing units]

| score | tho30/tho40 truth nodes: best line first, its work / the best (mean) | wil50 depth 2, four nodes: c9 taken, price / r31 | sko42 depth 2, eight nodes: price / the run's | wil50 depth 1, five nodes |
|---|---|---|---|---|
| plain sum | 6 of 6, 1.00 | 1 of 4, 0.57 | 1.07 | 1.00 |
| square | 6 of 6, 1.00 | 1 of 4, 0.57 | 1.03 | 1.00 |
| cube | 4 of 6, 1.09 | 3 of 4, 0.53 | 0.98 | 1.00 |
| 4th power | 3 of 6, 1.23 | 4 of 4, 0.49 | 0.97 | 1.00 |
| 8th power | 5 of 6, 1.14 | 4 of 4, 0.49 | 1.01 | 0.91 |
| exp, L = 3 | 6 of 6, 1.00 | 2 of 4, 0.54 | 1.03 | 1.00 |
| exp, L = 4 | 6 of 6, 1.00 | 3 of 4, 0.53 | 0.97 | 1.00 |
| exp, L = 5 | 6 of 6, 1.00 | 4 of 4, 0.49 | 0.97 | 1.00 |
| exp, L = 6 | 5 of 6, 1.14 | 4 of 4, 0.49 | 0.97 | 1.00 |

(wil50's depth-2 prices here are in firing units, where c49 reads 0.57 to 0.64; by final bounds c49 is 0.83
and c9 0.52, so the gap between the rows is wider than this column shows.) L = 5 is the one row without a
miss. Three cautions. The constant was picked on these 23 nodes and the window is one wide. The wil50 and sko42
columns are prices by an exponential law, so an exponential score agreeing with them is partly the law agreeing
with itself; the truth nodes are the independent column, and there every form up to L = 5 ties with the plain
sum. And the truth nodes' shortfalls are first-solve bounds while the others are a firing's.

**The unit.** A power's choice does not depend on the unit; the exponential's does, and smax is known only
when every child of every line is solved, which is what `sb.early` exists to avoid. The node's own gap (the
cutoff less the node's bound) is known beforehand. `score_norm.txt` runs both units over every firing (wil50
depth 2 now eight nodes, sko42 depth 2 eight, wil50 depth 1 eight). The gap is 1.05 to 1.23 of smax at wil50's
depth-2 nodes, and the size law's slope times the gap is 4.8 to 8.6 there: the constant the law itself would
give. With the gap as the unit, L from 4.5 to 10 takes c9 at all eight wil50 nodes (mean price 0.50 of r31),
L from 4.5 to 8 the cheapest-priced lines at sko42 (0.97 of the run's; 1.01 at 4, 0.99 at 9), and L up to 6.5
keeps r45 at wil50's depth 1 (from 7 on it moves to c9 or c40 at some nodes, cheaper by price). So the window
that was one wide with smax is 4.5 to 8 with the gap. At two nodes the gap is under smax (0.60 at sko42's
22:0,40:41, 0.44 at wil50's 21:11): a child's 150-iteration bound falls below its parent's there. The truth
nodes have no saved node bound, so the gap unit cannot be run on them; on smax they hold through L = 5.75
(`truth_powers.txt`), and since the gap is normally the larger, an L of 5 on the gap is the milder score.

**In the solver** (`sb.exp`, RUNNING.md; `latest/bnb.C`, `latest/settings.C`; on cognac since 81f514db, default
off, hashed only when set, so the settings hashes of the wil50, sko42 and sko49 recipes are unchanged): from
the depth given, a child's term is exp(L x shortfall / the node's gap) - 1 in place of the power, on the full
path and on `sb.early`'s. Replayed on the saved firing at 21:21,45:1 with `sb.exp = 5` (every child reused,
no solve): c9 277.5, c49 322.6, r31 530.5, r0 530.6, so c9, where the plain sum had taken c49 (11.73 against
11.86). With `sb.early = 1` the same choice from 115 of the 188 children: r0 is dropped after 8 children and
r31 after 13. `tests/sb_test.py` checks that `sb.exp = 0` is the power's tree and that the early path takes
the full path's lines; at its two instances the exponential takes the same lines as the power, so the suite
does not test a changed choice. The replay does.

## Measured to the end: c9 against r31 at four closed nodes

The price needed a measurement: a line other than the run's solved in full at a depth-2 node of wil50. The
four heaviest nodes are far too large for this container, so `d2/e2e.sh` takes four depth-2 nodes whose
subtrees the run had closed by Nov 28 (30 to 44 CPU h each under r31, 182 to 195 units short), nodes
that had no part in choosing the score's form or constant. At each: a firing over c9, c49, r31 and the top row
and column by marginal score (150 iterations, plain sum, no early stop); the line the exponential score takes
on the firing's shortfalls (`d2/e2e_firing/pick.txt`); every child of that line still open, solved to the end
from a cold start under the live run's recipe (`wil50_d2r10_g150xl2_sb.par`), one core each.

The score takes c9 at all four. The firing's own plain sum takes c9 at two, c0 at one (21:1,45:2) and c49 at
one (21:21,45:1). By the law in firing units c9 prices at 0.49, 0.53, 0.48 and 0.54 of r31, c49 at 0.61 to
0.70. `d2/e2e.txt`, CPU hours:

| node | the run, under r31's children | c9's open children | solved here | the law's price for them | here / run | over 0.81 | with the whole firing |
|---|---|---|---|---|---|---|---|
| 21:1,45:21 | 30.6 (2,974 nodes) | 24 | 12.75 (2,329 nodes) | 9.9 | 0.42 | 0.51 | 0.59 |
| 21:20,45:2 | 36.6 (3,616) | 28 | 11.36 (1,699) | 9.5 | 0.31 | 0.38 | 0.44 |
| 21:1,45:2 | 37.3 (4,390) | 29 | 10.67 (1,791) | 9.7 | 0.29 | 0.35 | 0.42 |
| 21:21,45:1 | 43.9 (4,345) | 28 | 15.76 (2,663) | 12.3 | 0.36 | 0.44 | 0.50 |
| all four | 148.4 | 109 | 50.53 | 41.4 | 0.34 | 0.42 | 0.48 |

**The last two columns are wrong, and the raw one compares two machines** (found Nov 30, by the controls of
the next section). The factor 0.81 is not this container against the run: the same four nodes solved here
under the run's own recipe cost 0.50 to 0.53 of what the run spent on them, same trees, so *here / run* for
r31 itself is 0.51, and c9's cold children against r31's children solved here are 50.5 CPU h against 76.0:
**0.67**, not 0.34 or 0.42. The table and the paragraphs below stand as the record of what was run and how
it was first read; the next section has the like-for-like figures.

How to read the three ratios (as first written). The node's own solve is left out on both sides. *Here / run* is raw. *Over 0.81*:
a cold start in this container is not the run's warm start on its machines; r31's own children solved cold
here cost 0.81 of what the run spent on the same 23 children (`d2/kids.txt`: 6.70 h against 8.24), so the raw
ratio flatters c9 by about that. That factor comes from 23 children at another node and ranges from x0.51 to
x1.78 by child; it is the weakest number in the row. *With the whole firing*: plus every solve of the firing
as it was run here, four or five lines in full with no early stop (2.2 to 2.6 CPU h), the dearest way to have
found the line. In the solver the firing would be cheaper (`sb.early` stopped the replay above at 115 of 188
children, and `sb.reuse` hands the chosen line's solves to its children), and the run's side already carries
r31's 48 first solves, so the true figure lies between the last two columns.

So c9 is worth what it was priced at, or better: 0.35 to 0.51 against prices of 0.48 to 0.54. The law
underprices both sides at these nodes: c9's children cost 1.1 to 1.3 times their price here, and r31's
children cost the run 1.5 to 2 times theirs (the law prices r31 at 0.49 to 0.66 of what the run spent). The
children under 50 units short, which the law has at a few minutes, cost 1.9 times their price: a cold child
pays for its own first solve whatever its size. The dearest children (21:1,45:21,25:9, 155 short, and
21:21,45:1,19:9, 150 short) took 3.82 and 2.90 h against prices of 2.18 and 1.93.

What this does not measure: the same line found and solved inside one run of the solver (the next section),
and nodes of the size that carry the run. These four hold 148 CPU h of the run's 13,100 in the tree of Nov
28; the four heaviest nodes, where c9 prices at the same 0.52, are priced at 400 to 860 CPU h under r31 each
and are still open.

## Inside the solver, against a control: 0.72 with the firing, 0.59 without

`d2/solver.sh` solves each of the four nodes twice from the node to the end, one process each, one binary
(`sb.exp` as on cognac at 81f514db), this machine, four processes at a time:

- **exp**: `d2/par/solver_exp.par`, the live recipe with strong branching at depth 2 too (`sb.depths = 1:2`,
  four rows and four columns by marginal score, 150 iterations), the exponential score (`sb.exp = 2:5`),
  `sb.early = 2`, `sb.reuse = 1`.
- **ctl**: the live recipe itself, which takes r31 at each node as the run did.

The firing took c9 at all four, from its own shortlist. `d2/solver.txt` (`d2/solver_read.py`), CPU hours, the
solver's own totals:

| node | exp: total | of it the firing (solves) | c9's children | ctl: total | r31's children | exp / ctl | children alone | ctl / the run |
|---|---|---|---|---|---|---|---|---|
| 21:1,45:21 | 14.24 (2,376 nodes) | 2.05 (154) | 12.04 (24) | 16.07 (3,021) | 15.91 | **0.89** | 0.76 | 0.52 |
| 21:1,45:2 | 11.09 (1,791) | 2.23 (176) | 8.70 (29) | 19.85 (4,391) | 19.71 | **0.56** | 0.44 | 0.53 |
| 21:20,45:2 | 13.79 (1,792) | 3.35 (263) | 10.26 (28) | 18.78 (3,571) | 18.62 | **0.73** | 0.55 | 0.51 |
| 21:21,45:1 | 16.40 (2,665) | 2.29 (191) | 13.96 (28) | 21.90 (4,209) | 21.74 | **0.75** | 0.64 | 0.50 |
| all four | 55.52 | 9.92 | 44.96 | 76.60 | 75.98 | **0.72** | 0.59 | 0.51 |

How to read it. *exp / ctl* is the answer to "what does the node cost with the firing and the score, against
the run's recipe": everything counted on both sides, same machine. *Children alone* is the line's worth with
the choice free. *ctl / the run* is this machine against the run's, on the same trees (the controls' node
counts are the run's to within a few nodes): about 0.51, which is what the earlier 0.81 should have been.

- **The line is better, by less than the price said.** c9's children cost 0.59 of r31's; the law priced them
  at 0.48 to 0.54. Node by node the ratio runs from 0.44 to 0.76, wider than the prices' range.
- **The firing gives back a third of the gain at this size.** 2.1 to 3.4 CPU h a node, 18% of the exp total.
  Of a firing, c9 itself is 0.50 to 0.58 CPU h; the rows of the shortlist take 0.7 to 1.8 and are never
  close; c40 is the only close rival (within 1 to 3% on score). With c9 alone solved the four nodes would
  total 47.8 CPU h, **0.62** of the control: the ceiling for any cheaper way of finding the line. c9 is 3rd or
  4th among the columns by marginal score at three of the nodes, so `sb.k = 2` would miss it.
- **Inside the run the children are cheaper than cold.** c9's children here cost 0.82 to 0.94 of the same
  children solved cold by `e2e.sh` (44.96 against 50.53), `sb.reuse` and the warm start together.
- **A light node loses.** The firing costs the same 2 CPU h at a node worth 1 CPU h, and the median closed
  depth-2 node of the run is 1.8 run CPU h. At depth 2 this needs the gap gate (`sb.gap`), not measured here.

## Rule 10's own cells: QPB shortlists c9 and cannot choose it

Rule 10 already is an exponential score (`branch.la_exp = 32` in the live recipe), on the children's QPB
bounds, and it takes r31. Would another constant take c9, for nothing? `QAP_LA_TRACE` (a diagnostic, session
branch) writes rule 10's cells at a node; `d2/la.txt` (`d2/la.py`) reads them at the four nodes (2,304 cells,
96 lines each; QPB closes little: a child is 1,600 to 2,200 short of a gap of 2,200):

- **No constant takes c9.** r31 is first of 96 at every constant from 1 to 256, at all four nodes.
- **c9 is on QPB's shortlist.** 3rd or 4th at every constant up to 32 (r31, c40, c9, then c0, c49 or r39).
  c40 is the line the DNN firing has closest to c9.
- **Within a line the two bounds agree; across lines they do not.** A child's QPB shortfall and its shortfall
  after 150 DNN iterations have rank correlation 0.64 to 0.97 within a line. But r31 has the least mean QPB
  shortfall of the lines the firing solved (1,848 to 1,906) and the most mean DNN shortfall (67 to 75, against
  35 to 41 for c9).

So the choice needs DNN bounds. What QPB could do is pick the firing's candidates: rule 10's first two
columns are c40 and c9 at all four nodes at the constants from 2 to 16, about 1.1 CPU h of solves where the
firing's eight lines took 2.1 to 3.4. That is arithmetic on these four nodes, not a run.

## Where the run's work is, and four heavier nodes stopped part-way

The tree of Nov 30 (4:47 PM PST): 221 depth-2 nodes branched, all on r31; 24,400 CPU h under them. The 197
closed hold 3,360 (median 1.8, three quarters under 12, the largest 296); the 24 open hold 21,000, the ten
heaviest 16,000 (900 to 2,400 each, 23 to 36 of their 48 children closed). The four nodes of the last two
sections are 31 to 44. At the heavy end a firing is a few percent of the node, so the whole question there is
the children's ratio.

The exp arm of `d2/solver.sh` was started on Nov 30 at the four heaviest closed nodes, with no control (the
run's CPU under each node times the machine factor 0.51 stands in for one). The firing took c9 at all four
(1.85, 1.66, 2.03 and 3.43 CPU h). The runs were stopped on Dec 2, unfinished, 24 to 27 hours of computing
in (the container slept four hours in between and restarted once). The solver takes c9's children from row 49
down, and each run had closed the children of rows 49 to 26 or so. `d2/heavy.txt` (`d2/heavy.py`), CPU hours
on this machine:

| node | under r31: the run's CPU under the node x 0.51 | under c9 when stopped: spent | c9's children closed, of all | the closed ones: cost / the law's price | the rest, priced by the law | projected total under c9 | projected / r31 |
|---|---|---|---|---|---|---|---|
| 21:1,45:20 | 151 | 27.1 | 16 of 37 | 1.25 | 51.8 | 78.9 | **0.52** |
| 21:0,45:41 | 107 | 26.9 | 15 of 33 | 1.21 | 27.6 | 54.5 | **0.51** |
| 21:0,45:11 | 104 | 27.1 | 19 of 40 | 1.04 | 35.8 | 62.9 | **0.60** |
| 21:10,45:11 | 80 | 24.0 | 16 of 36 | 1.02 | 22.6 | 46.6 | **0.58** |
| all four | 443 | 105.1 | | 1.13 | 137.8 | 242.8 | **0.55** |

How to read it. The first column is what the node cost under r31, on this machine's scale. *Spent* is
measured: the firing, the node, the closed children and one open child each. *The law* is fitted at these
four nodes on r31's own 157 branched children, each child's final shortfall against the CPU under it in the
run times 0.51: ln h = -2.15 + 0.0257 s, rms factor 1.25, shortfalls 8 to 183. *Cost / the law's price*
asks whether a closed child of c9 costs what a child of r31 that short costs: 1.13 over the 38 closed
children that branched (median by child 0.92; the dearest few are over). *The rest* is model: an open child
at its final shortfall less what it has spent, an unstarted child at its firing shortfall less the offset
between the firing's bound and the final one, measured on the children solved here (38 to 44 units; 42 to
47 at 21:1,45:0 before). The 76 unstarted children are projected at 0 to 164 short, inside what was
measured for c9 (4 to 175) and for the law (to 183), so nothing is extrapolated in size.

- **0.55 as priced; 0.59 if the rest runs 1.13 over its price as the closed children did;** 0.70 and 0.86
  if it ran 1.5 and 2 times over. 43% of the projected total is measured.
- It agrees with the smaller nodes, where c9's children alone were 0.59 of r31's and the law in firing units
  had said 0.48 to 0.54: the law runs somewhat low for c9 at both sizes.
- What could make it wrong: the unstarted children are the low rows (25 down to 0), and whether a child of a
  low row costs more at equal shortfall than a child of a high row was not looked at; and the reference is
  the run's CPU times 0.51, a factor measured at four smaller nodes.
- The open nodes that carry the run are 900 to 2,400 run CPU h, five to fifteen times these. Nothing here
  reaches them.

## Does the pricing hold? The checks

1. **Where the truth is known** (`price_check.txt`): at the tho30 and tho40 truth nodes, fit the law on one
   line's children alone, price the other seven, compare with their solved subtrees. Over 252 (fitted line,
   other line) pairs the predicted ratio is 0.97 of the true one at the median, rms factor 1.33. Of the 88
   pairs priced under 0.7 of the fitted line, 94% are truly cheaper and the true ratio's median is 0.50. Those
   subtrees are hundreds to thousands of nodes; wil50's are far larger. [m]
2. **Whether the law depends on the line** (`line_effect.txt`): the run takes one line at depth 2, but many
   below. Over the children at depths 4, 5 and 6 with closed subtrees (4,390, 4,027 and 2,071, under thousands
   of parents) the work at equal shortfall differs by the parent's line by a standard deviation of 4%, 10% and
   4%; the extremes are x0.89 and x1.16. Children of c9 and c49, the lines in question, sit at x0.90 to x1.04.
   Rows against columns: x0.90 to x0.98. And r31's children are not unusually cheap: at 150 units short a
   closed subtree costs 1.8 h at depth 3 (all r31's), 1.6 at depth 4, 1.2 at depth 5, 0.9 at depth 6. [m]
   Those shortfalls are each child's own first solve, which is why this check did not see the offset.
3. **Children of the other lines, solved**: the section above. It found the offset; in final units the lines
   cost alike.

## Depth 1, for the record

`lines_price_d1.txt`: at the five depth-1 nodes fired in `../wil50_sb`, the run's r45 is the cheapest line at
three and within 0.83 of it at the other two (c9). The depth-1 exponent is worth at most 8% there.

## What is not shown

- At the four heaviest nodes no line but r31 has been solved in full: 0.52 there is still a price. The
  measurement above is at nodes 182 to 195 short; the heavy ones are 295 to 327, with children 200 short
  whose subtrees only r31 has, most still open.
- Final bounds for c9 and c49 at one node of the heavy four; the other three are by model.
- Any node of the size that carries the run solved under c9 to the end. The in-solver measurement is at
  nodes of 31 to 44 run CPU h; the runs at nodes of 156 to 296 were stopped with half of c9's children closed
  and the rest is priced, not solved; the open nodes are 900 to 2,400 and growing.
- A whole run with `sb.exp` at depth 2: the gate that keeps the firing off the light nodes (which `sb.gap`
  value; `where.py` has what a gate on the shortfall would fire on), and what the changed tree does to the
  cut pools and warm starts the run hands down.
- A firing over rule 10's first columns alone (the candidates by QPB, not by marginal score).
- Depth 2 only. The score's form at depths 0 and 1, where the live recipe fires, is untested beyond the eight
  depth-1 firings, where L = 5 on the gap takes the run's line.
- The machine factor 0.51 is four nodes under one parent family (21:x, 45:y), four processes at a time here.
- What rule 9 would take at depth 2 of wil50 was not run. Rule 10 at depth 2 came to wil50 from sko42, where it
  halved rule 9's nodes on five subtrees (`../branching_lab/ucheap`); it was not measured on wil50.

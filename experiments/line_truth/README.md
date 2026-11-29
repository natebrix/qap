# line_truth: what a branching line costs, read from wil50's own tree

Nov 27-29, cloud container (4 cores), session branch `claude/cool-babbage-ilnogj`. The question: at the nodes
that carry wil50's work, is the line the run branches on the cheapest one, and can a strong-branching firing
find a cheaper one? The evidence is the published tree of the live run `wil50-261126` (qap `coord/tree.py`,
fetched through the site's proxy by `fetch_tree.py`, never from the bucket) and firings run here at its nodes.

**The result.** At wil50's four heaviest depth-2 nodes the run branches on row 31 (rule 10: every line, the size
score on the children's QPB bounds; it takes r31 at all 162 depth-2 nodes). A DNN strong-branching firing at
each (`sb.depths = 2:2`, four rows and four columns by marginal score, r31 added) ranks r31 last of the nine
lines by its own score and takes a column, c9 or c49.

- **Column 9 is worth about half of row 31.** At the node where every child of the three lines has its final
  bound (21:1,45:0), c9 prices at **0.52** of r31 by the size law of the run's own subtrees, and stays at 0.48
  to 0.64 whatever the law's slope. [price: model; bounds: m]
- **Column 49, the firing's choice at three of the four nodes, is worth little: 0.90** there, and above 1 if
  the slope is 0.025 or more. The firing reads a child after 150 iterations and no cut phase, and that reading is
  further from the child's final bound on some lines than on others: 43 to 61 units above the final shortfall
  for r31's children, 42 to 47 for c9's, 25 to 33 for c49's. It flatters c49. [m]
- The first price in this study, 0.57 for the firing's line from the firing's own shortfalls, was too good: by
  the measured offsets it is 0.77 over the four nodes (c9 alone: 0.52).
- So the gain at depth 2 is there, and a firing as configured (plain sum, 150 iterations) mostly misses it.
  On the firing's own shortfalls the 4th and 8th powers take c9 at all four nodes; on final shortfalls every
  power does.
- **Twice the iterations does not mend the plain sum.** A firing at 21:1,45:0 with 300 iterations a child
  closes about 30% of the gap to the final bounds on each line at twice the cost, and still takes c49. [m]
- **At sko42 there is nothing to gain at depth 2.** At the eight heaviest depth-2 nodes of the run of record
  (`sko42-261124`, closed), rule 10's line is the cheapest by price or within 9% of it; the firing's plain sum
  takes a line 7% dearer on the whole. [price: model]
- **One score form takes the right line everywhere tested:** the sum of exp(5 s / smax) - 1 over a line's
  children, the size law's own shape with the node's largest shortfall as the unit. It takes c9 at wil50's
  four nodes, the cheapest-priced line at sko42's eight, the run's line at wil50's five depth-1 nodes, and the
  best line at all six truth nodes of tho30 and tho40 (measured ends). No power does all four: powers 1 and 2
  miss at wil50 and sko42, powers 3 and up miss at the truth nodes. The constant was chosen on these same 23
  nodes (4 misses one wil50 node, 6 one truth node), so this is a fit, not a test.
- **Tested where it was not fitted, and measured to the end** (Nov 28-29). At four more depth-2 nodes of
  wil50, ones whose subtrees under r31 the run had closed, a firing scored by that form takes c9 at all four
  (the plain sum at two). Every open child of c9 was then solved here to the end, cold, under the run's
  recipe. The children cost **0.29 to 0.42** of what the run spent under r31 (50.5 CPU h against 148.4:
  0.34), **0.42** over the four once the cold start's own advantage is taken out (0.35 to 0.51), and **0.48**
  with the whole firing added (0.42 to 0.59). The price said 0.48 to 0.54. [m]
- **The solver has the form as a setting, `sb.exp`, off by default** (on cognac since 81f514db, Nov 29; no
  recipe sets it).
  Its unit is the node's own gap, known before any child is solved, so it works with `sb.early`; with that
  unit any L from 4.5 to 8 takes the cheap line at all 24 fired nodes of wil50 and sko42.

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
| `d2/solver.sh`, `d2/par/solver_exp.par`, `d2/solver/` | one solver process from each of those nodes to the end with `sb.exp = 2:5`, `sb.early` and `sb.reuse` at depth 2; the live recipe at the first as the control (running) |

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

How to read the three ratios. The node's own solve is left out on both sides. *Here / run* is raw. *Over 0.81*:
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

What this does not measure: the same line found and solved inside one run of the solver (early stop, reuse,
warm starts; `d2/solver.sh` runs that at the same four nodes, with the live recipe at one as the control,
started Nov 29), and nodes of the size that carry the run. These four hold 148 CPU h of the run's 13,100 in
the tree of Nov 28; the four heaviest nodes, where c9 prices at the same 0.52, are priced at 400 to 860 CPU h
under r31 each and are still open.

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
- A run of the solver with `sb.exp` and `sb.early` (and `sb.reuse`) at depth 2 from start to end at one node:
  the total with the firing as the solver would run it. The measurement above was assembled from a firing
  and separate cold solves.
- Depth 2 only. The score's form at depths 0 and 1, where the live recipe fires, is untested beyond the eight
  depth-1 firings, where L = 5 on the gap takes the run's line.
- The cold-start factor 0.81 comes from 23 children at one other node.
- What rule 9 would take at depth 2 of wil50 was not run. Rule 10 at depth 2 came to wil50 from sko42, where it
  halved rule 9's nodes on five subtrees (`../branching_lab/ucheap`); it was not measured on wil50.

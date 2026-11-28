# eigrefresh: what the tracker's full refresh corrects, and a residual-driven refresh (Nov 28 2026)

Question (Nathan, Nov 28): the subspace tracker in `latest/dnn.C` (`proj_psd_subspace`) takes a full
eigendecomposition every `dnn.refresh` iterations (40 in the wil50 recipe, 120 by default). Could a free
residual monitor, ||WY - YH||_F^2 = ||WY||_F^2 - ||H||_F^2, decide when to refresh instead
(`../wil50_feasibility/roadmap/admm/projection.md`, idea 4)? And is there structure in W to exploit?

Host: the 4-vCPU 2.1 GHz Xeon cloud container with AMX, one BLAS thread, one process per core, up to four
at a time, so CPU seconds carry several percent of noise between arms (a 300-iteration solve took 97.8 s in
one arm and 89.5 s in another that did slightly more work on the same core); iteration counts and bounds are deterministic. Settings: the live wil50
recipe (`infra/phase1/recipes/wil50_d2r10_g150xl2.par`: degree 3, tight lambda, PRSM (1, 1), refresh 40,
AMX, the two-phase beta), cutoff 48,814.05. wil50 only: one cold depth-3 node, six warm depth-3 children
of one parent and eight warm depth-4 children of another.

## Answer

**The refresh corrects almost nothing after a solve's first one, so there is nothing for a monitor to
time. Dropping the scheduled refresh on these nodes loses no fathom and no measurable bound, and removes
3 to 4% of the CPU of any solve longer than 40 iterations.** The monitor itself works as a measure of the
projection's error (within about 1.3x of the true error everywhere it was checked), but it cannot see the
one thing a refresh repairs, which is negative eigenvalues outside the block.

What the tracker loses against an exact projection is not staleness. It is a steady lag of 5 to 8
iterations on a cold solve and about 2 iterations at the start of a warm one, the same just after a refresh
as 25 iterations after it. It comes from a cluster of several hundred eigenvalues near zero that a degree-3
filter cannot sort by sign.

## 1. The cold node: exact projection, refresh 40, refresh 120, no scheduled refresh

Node `18:43,11:29,46:44` (m = 47, K = 2,117), 300 iterations. The beta schedule switches at the first
refresh at or after iteration 60, so the refresh interval moves the switch (iteration 83 at refresh 40, 60
with an exact projection). All arms here force it to iteration 60 (`logs/force.par`), which also puts a
refresh there. Bound minus the exact arm's:

| iteration | exact lb | refresh 40 | refresh 120 | none after 60 |
|---|---|---|---|---|
| 40 | 42,155.95 | -442.75 | -442.75 | -442.75 |
| 60 | 47,089.18 | -254.39 | -294.57 | -294.57 |
| 100 | 48,293.91 | -29.74 | -31.31 | -31.31 |
| 150 | 48,468.65 | -11.06 | -10.38 | -10.38 |
| 200 | 48,521.57 | -5.51 | -6.01 | -5.92 |
| 300 | 48,566.58 | -2.38 | -2.68 | -2.71 |

Six refreshes between iterations 60 and 300 are worth 0.3 at iteration 300, where the bound rises 0.3 an
iteration. The tracker's lag behind the exact projection is 5 to 8 iterations from iteration 100 on.

**A side finding on the beta schedule.** With the switch left where the refresh puts it (iteration 83),
the same refresh-40 run is 56 higher at iteration 100, 9 at 200 and 3.8 at 300 than with the switch at 60
(`logs/n2_r40_unforced.log` against `logs/n2_r40_mon.log`). On this node the
timing of the switch matters ten times more than every refresh after it. It also means a refresh setting
cannot be compared across values that move the switch (40 and 80 put it at 81 to 83, 120 puts it at 121).
One node; not followed up.

## 2. What the error is (`EIGMON`, an exact double eigendecomposition every 5th step)

`err` = ||N_tracked - N_true||_F, the error of the negative part the tracker subtracts; `dW` = ||W - W_prev||_F.

| step | since refresh | tracked negatives | true negatives | true negatives outside the block | err | monitor | err / dW |
|---|---|---|---|---|---|---|---|
| refresh 40: 15 | 14 | 39 | 469 | 449 | 0.221 | 0.078 | 0.44 |
| 40 | 39 | 339 | 538 | 233 | 0.246 | 0.194 | 0.44 |
| 45 | 3 | 489 | 574 | 54 | 0.141 | 0.157 | 0.23 |
| 105 | 4 | 628 | 693 | 1 | 0.051 | 0.062 | 0.24 |
| 125 | 24 | 609 | 732 | 112 | 0.050 | 0.051 | 0.33 |
| 205 | 22 | 606 | 714 | 104 | 0.015 | 0.018 | 0.16 |
| 225 | 1 | 611 | 684 | 5 | 0.012 | 0.016 | 0.13 |
| 290 | 25 | 595 | 718 | 124 | 0.009 | 0.011 | 0.12 |
| no refresh after 60: 125 | 65 | 592 | 740 | 142 | 0.062 | 0.055 | 0.38 |
| 205 | 145 | 588 | 755 | 183 | 0.025 | 0.022 | 0.21 |
| 285 | 225 | 586 | 766 | 205 | 0.018 | 0.013 | 0.16 |

- The tracker undercounts the negative eigenvalues all run: about 600 against 720 true ones, and 100 or
  more true negative directions lie outside its block within 20 iterations of a refresh. They are tiny
  (the error they make is 5e-4 of ||N||), but the error is 12 to 45% of the step dW, which is the scale an
  inexact ADMM cares about.
- A refresh brings the block back to the true count and the error does not fall with it: 0.012 one step
  after a refresh (step 225) against 0.015 twenty steps before. The error is set by how far W moves in a
  step, not by the block's age.
- Without refreshes the count of outside directions creeps up (142 to 205 over 160 iterations) and the
  error is 1.5 to 2x the refreshed run's late on. That costs the 0.3 of section 1.
- The monitor equals the block's true residual to four digits (`true_res` and `cheap_res` in the logs),
  and is within 0.8 to 1.4x of `err` after iteration 40. It reads low exactly where a refresh would help
  (0.013 against 0.018 at step 285), because it cannot see outside the block.
- In the first 40 iterations of a cold solve the block is far too small (39 tracked against 469 true at
  step 15): the block starts from the first W, which has few negative eigenvalues, and grows one guard at
  a time. Extra refreshes at 10, 20, 30, or eight of them before iteration 50, recover 3 to 5 of the 30
  lost at iteration 100 and 0.3 to 0.4 at 280 (`n2_ref3`, `n2_ref8`), less than they cost.
- An exact projection for the first 60 iterations and the tracker after (`n2_sw60`): -17 at 100 and -1.7
  at 280, against -30 and -2.5. So more than half of the lag is made after iteration 60, by the steady error,
  not by the start.

## 3. Structure in W: none in blocks; the spectrum is concentrated, and that does not help

The spectra at steps 20, 100, 200, 300 of the refresh-40 run (`logs/spec_r40_steps.txt`):

| step | negative / positive | lambda_min, lambda_max | negatives holding 99% / 99.99% / 99.9999% of ||N||_F^2 | eigenvalues within 1e-3 / 1e-2 of the largest |
|---|---|---|---|---|
| 20 | 487 / 1,630 | -0.28, 1.32 | 225 / 426 / 474 | 95 / 931 |
| 100 | 726 / 1,391 | -4.87, 2.81 | 112 / 379 / 616 | 382 / 1,519 |
| 300 | 721 / 1,396 | -5.50, 4.06 | 98 / 335 / 527 | 827 / 1,653 |

Late in a solve 1,650 of the 2,117 eigenvalues are within 1% of the largest in magnitude, and a hundred
negative ones carry 99% of the negative part. That looks like low rank, and it is not usable as such: the
projection has to be right to a fraction of dW (0.08 at step 300, against ||N|| = 19.6), which is
99.9999% of ||N||^2, and that takes 527 of the 721, about what the tracker already carries. This is the
measured form of the earlier statements that the ranks are 1,500 and 600 and that looser projections lose
iterations. Block structure was not tested here; `roadmap/admm/projection.md` gives the reasons there is
none below the root (the grid's group has order 4 and a node's fixed locations break it; W is dense).

## 4. Warm children, the search's main class

Six depth-3 children of `18:43,11:29` (all misses, run to 300 iterations; `logs/warm_*.log`) and eight
depth-4 children of `18:43,11:29,46:44` (five fathom; `logs/d4_*.log`), each warm-started from the parent's
Y and Z (`-Q b`). Arms: refresh 40; no scheduled refresh in the warm solve (one at its first iteration);
the exact projection.

Depth 3, bound minus refresh 40's, the range over the six children:

| iteration | no scheduled refresh | exact |
|---|---|---|
| 10 | 0 | +8.8 to +13.2 |
| 20 | 0 | +8.0 to +12.0 |
| 50 | +0.1 to +1.8 | +4.7 to +7.0 |
| 80 | -0.36 to -0.15 | +2.0 to +2.5 |
| 100 | -0.01 to +1.95 | +1.6 to +3.8 |
| 300 | +0.2 to +0.8 | +0.5 to +1.0 |

Depth 4:

| child | refresh 40 | no scheduled refresh | exact, first 20 iterations | degree 4, first 20 | degree 5, first 10 |
|---|---|---|---|---|---|
| 0:7 | fathom 35 | fathom 35 | fathom 33 | 34 | 34 |
| 0:35 | fathom 27 | fathom 27 | fathom 25 | 26 | 27 |
| 0:42 | fathom 21 | fathom 21 | fathom 19 | 20 | 20 |
| 0:49 | fathom 80 | fathom 80 | fathom 79 | 80 | 80 |
| 0:28 | fathom 350 | fathom 337 | fathom 339 | 351 | 350 |
| 0:0, 0:14, 0:21 | miss | miss, within 0.5 at 300 | miss | miss | miss |

- **No scheduled refresh: the same five fathoms, one of them 13 iterations sooner, the bound within 0.7 at
  every check and 0.1 to 0.5 higher at 300.** The refreshes it drops are 14.6 s of the eight children's
  450 s (3.2%) and 24.3 of the six depth-3 children's 620 s (3.9%), at 0.48 to 0.53 s a refresh. A solve
  that ends before iteration 40 has no scheduled refresh to drop.
- The exact projection is 8 to 23 ahead in a warm solve's first 20 iterations and fathoms the short ones
  2 iterations sooner (77 against 83 over three), at twice the CPU. A higher filter degree over those
  iterations buys a third of that bound and 1 iteration of 28 for 5% more CPU on those solves. Not a gain.

## 5. What follows

1. A residual-driven refresh is not worth building. The measurements say "refresh at a solve's first
   iteration and at a beta switch, and not otherwise"; the block-growth rule and the eigenvalue-bound test
   stay as the safeguards they are now.
2. Candidate setting, not adopted here: a long `dnn.refresh` for wil50 in place of 40, worth 3 to 4% of
   the CPU of solves past 40 iterations. Before that: the same comparison on more nodes (all32 cold, and
   the node-10 subtree in the search, as `speed/nov6_core` asked of refresh 80), with the beta switch
   pinned so the interval does not move it, and a cut-phase solve of 1,000 to 2,500 iterations, where the
   creep of section 2 has longer to run. The amx study chose 40 over 120 and nov6_core found 80 "not
   free"; both comparisons moved the beta switch or predate it, so they do not contradict this, and they
   are the reason to rerun on all32 before changing a recipe. The live run's recipe is not touched.
3. The tracker's real cost is the steady lag (5 to 8 iterations cold, 2 at the start of a warm solve),
   made by the near-zero cluster. Degree, guard and refresh have each been tried against it. What has not:
   a filter that is sharp at zero specifically (the interval damped is [theta_top, lam_hi], with theta_top
   between 6e-4 and 1e-2 in these logs against lam_hi of 1.4 to 4.4, so eigenvalues at -0.01 and +0.01 are
   amplified alike).

## Files

- `latest/dnn.C`: the diagnostics, all off unless set in the environment (the default trace is unchanged,
  checked on 120 iterations of the cold node): `EIGMON=N` (and `EIGMON_SPEC=file`), `EIGSWITCH=N`,
  `EIGREF_AT=a,b,...`, and for warm calls `EIGEXACT_WARM=1`, `EIGREF_WARM=N`, `EIGSWITCH_WARM=N`,
  `EIGDEG_WARM=D:N`. They are plain `getenv` names, outside the settings registry and its hash.
- `logs/n2_*.log`: the cold node (`exact`, `r40_mon`, `r120`, `rinf_mon`, `sw60`, `sw60_rinf`, `ref3`,
  `ref8`); `logs/warm_*.log`, `logs/d4_*.log` and `logs/d4.sh`: the warm children; `logs/force.par`: the
  recipe with the beta switch forced to iteration 60; `logs/spec_r40_steps.txt`: four spectra.

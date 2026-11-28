#!/bin/bash
# d2/more.sh: what follows d2/kids.sh's first list. The first bounds of the columns' other children (roots.sh
# over kids/roots.txt; mark "all" in kids/roots/done.txt), then further r31 controls solved to the end (kids.sh
# over kids/list2.txt, smallest first; mark "more" in kids/done.txt), four processes at a time; then, on one
# core beside the sko42 firings (s42/chain.sh with P=3), a firing at 21:1,45:0 with 300 iterations a child over
# c9, c49, r31 and the first row and column by marginal score: does a longer firing read the lines as their
# final bounds do? Restartable: finished work is skipped. Waits for any solve still running first.
D=$(cd "$(dirname "$0")"; pwd)
while pgrep -f 'bnbdrv.*wil50t.dat' > /dev/null; do sleep 30; done
"$D/roots.sh"
LIST=$D/kids/list2.txt MARK=more "$D/kids.sh"
grep -q "^21-1_45-0_i300 exit 0" "$D/runs/done.txt" || PAR=$D/par/d2_i300_k1.par SUFFIX=_i300 "$D/run.sh" 21:1,45:0 c9,c49,r31

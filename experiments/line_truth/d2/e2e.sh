#!/bin/bash
# d2/e2e.sh: the end-to-end measurement. At depth-2 nodes of wil50 whose subtrees under r31 are closed in the
# live run: a firing over c9, c49, r31 and the top row and column (par/d2_k1.par), then every open child of the
# line the exponential score takes (e2e_pick.py) solved to the end (line.sh). Restartable: finished firings
# and children are skipped, an unfinished child resumes from its checkpoint.
D=$(cd "$(dirname "$0")"; pwd); NODES=${NODES:-"21:1,45:21 21:20,45:2 21:1,45:2 21:21,45:1"}
for n in $NODES; do t=${n//:/-}; t=${t//,/_}; grep -q "^$t exit 0" "$D/runs/done.txt" || echo "$n"; done | PAR=$D/par/d2_k1.par xargs -P 4 -I{} "$D/run.sh" {} c9,c49,r31
[ -s "$D/e2e/list.txt" ] || python3 "$D/e2e_pick.py" $NODES > "$D/e2e/list.txt" 2> "$D/e2e/pick.txt"
"$D/line.sh"

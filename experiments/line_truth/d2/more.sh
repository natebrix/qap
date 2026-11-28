#!/bin/bash
# d2/more.sh: what follows d2/kids.sh's first list, on the cores as they free, two chains of two processes:
#   list2a (two large r31 controls)  ->  roots2 (first bounds, roots.sh)  ->  list2b2 (r31 controls)
#   the first list's last two        ->  roots1                           ->  list2b1
# WAITA=1: list2a is already running, wait for its mark instead of starting it.
# Marks: more-a, more-b1, more-b2 in kids/done.txt; r1, r2 in kids/roots/done.txt. Restartable (finished work is skipped).
D=$(cd "$(dirname "$0")"; pwd)
w() { while ! grep -q "^$1 exit" "$D/kids/$2done.txt" 2>/dev/null; do sleep 60; done; }
(if [ -n "${WAITA:-}" ]; then w more-a ""; else LIST=$D/kids/list2a.txt P=2 MARK=more-a "$D/kids.sh"; fi
 LIST=$D/kids/roots2.txt P=2 MARK=r2 "$D/roots.sh"; LIST=$D/kids/list2b2.txt P=2 MARK=more-b2 "$D/kids.sh") &
(w all ""; LIST=$D/kids/roots1.txt P=2 MARK=r1 "$D/roots.sh"; LIST=$D/kids/list2b1.txt P=2 MARK=more-b1 "$D/kids.sh") &
wait

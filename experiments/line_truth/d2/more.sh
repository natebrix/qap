#!/bin/bash
# d2/more.sh: what follows d2/kids.sh's first list, four processes at a time: the first bounds of the columns'
# other children (roots.sh over kids/roots.txt; mark "all" in kids/roots/done.txt), then further r31 controls
# solved to the end (kids.sh over kids/list2.txt, smallest first; mark "more" in kids/done.txt).
# Restartable: finished work is skipped.
D=$(cd "$(dirname "$0")"; pwd)
"$D/roots.sh"
LIST=$D/kids/list2.txt MARK=more "$D/kids.sh"

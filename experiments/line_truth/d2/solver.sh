#!/bin/bash
# d2/solver.sh: the line found and solved inside one run of the solver. At each of e2e.sh's four nodes, one
# process from the node to the end (-F NODE, cold, as every solve here) under par/solver_exp.par: the live
# recipe with strong branching at depth 2 too (4 rows and 4 columns by marginal score), the exponential score
# (sb.exp = 2:5), early stop and reuse. And the control, at the first node only: the live recipe itself, which
# takes r31 there as the run did, so the same node is solved both ways by one binary on one machine.
# JOBS is "ARM NODE" a line (ARM: exp or ctl), P (default 4) at a time. Resumable as line.sh: a finished job
# is skipped, a killed one resumes from its checkpoint, a firing from its progress file. Output in solver/.
set -uo pipefail
D=$(cd "$(dirname "$0")"; pwd); CAP=${CAP:-400000}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
JOBS=${JOBS:-"ctl 21:1,45:21
exp 21:1,45:21
exp 21:20,45:2
exp 21:1,45:2
exp 21:21,45:1"}
one() {
  local arm=$1 node=$2 tag rc=1 par; tag=$(echo "$node" | tr ':,' '-_').$arm
  grep -q "^$tag exit" "$D/solver/done.txt" 2>/dev/null && return
  par=$D/par/solver_exp.par; [ "$arm" = ctl ] && par=$D/../../../infra/phase1/recipes/wil50_d2r10_g150xl2_sb.par
  cd "$D/../../../latest" || return
  local common=(-p "$par" -s SYM/wil50t.sym -t "$CAP" -k 900 -o "$D/solver/$tag.state")
  export QAP_NODE_TRACE="$D/solver/$tag.nodes.txt" QAP_SB_TRACE="$D/solver/$tag.sb.txt" QAP_SB_PROGRESS="$D/solver/$tag.progress.txt"
  if [ -s "$D/solver/$tag.state" ]; then
    echo "== resume $(date -u +%FT%TZ)" >> "$D/solver/$tag.out.txt"
    "${BIN:-./bnbdrv}" "${common[@]}" -r "$D/solver/$tag.state" ../qaplib/wil50t.dat >> "$D/solver/$tag.out.txt" 2>&1; rc=$?
  fi
  if [ $rc -ne 0 ] && [ $rc -ne 3 ]; then
    rm -f "$D/solver/$tag.state" "$D/solver/$tag.nodes.txt"; echo "== start $(date -u +%FT%TZ)" >> "$D/solver/$tag.out.txt"
    "${BIN:-./bnbdrv}" "${common[@]}" -u 48818 -F "$node" ../qaplib/wil50t.dat >> "$D/solver/$tag.out.txt" 2>&1; rc=$?
  fi
  echo "$tag exit $rc $(grep -E "^ *(Nodes:|Total Time)" "$D/solver/$tag.out.txt" | tail -2 | tr -s ' ' | tr '\n' ' ')$(date -u +%FT%TZ)" >> "$D/solver/done.txt"
}
export -f one; export D CAP
mkdir -p "$D/solver"
echo "$JOBS" | xargs -P "${P:-4}" -L 1 bash -c 'one $0 $1'
echo "${MARK:-all} exit 0 $(date -u +%FT%TZ)" >> "$D/solver/done.txt"

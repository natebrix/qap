#!/bin/bash
# d2/line.sh: every child in LIST (default e2e/list.txt, from e2e_pick.py: its three fixes first on the line)
# solved to the end under the live run's recipe, one process each, P (default 4) at a time, in e2e/. Unlike
# kids.sh a child killed part way (a container restart) resumes from its checkpoint (-k 900, -r), so a child
# of many CPU hours finishes. One line a child in e2e/done.txt; "MARK exit 0" (default all) at the end.
set -uo pipefail
D=$(cd "$(dirname "$0")"; pwd); CAP=${CAP:-172800}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
one() {
  local node=$1 tag rc=1; tag=$(echo "$node" | tr ':,' '-_')
  grep -q "^$tag exit" "$D/e2e/done.txt" 2>/dev/null && return
  cd "$D/../../../latest" || return
  local common=(-p ../infra/phase1/recipes/wil50_d2r10_g150xl2_sb.par -s SYM/wil50t.sym -t "$CAP" -k 900 -o "$D/e2e/$tag.state")
  if [ -s "$D/e2e/$tag.state" ]; then
    echo "== resume $(date -u +%FT%TZ)" >> "$D/e2e/$tag.out.txt"
    QAP_NODE_TRACE="$D/e2e/$tag.nodes.txt" "${BIN:-./bnbdrv}" "${common[@]}" -r "$D/e2e/$tag.state" ../qaplib/wil50t.dat >> "$D/e2e/$tag.out.txt" 2>&1; rc=$?
  fi
  if [ $rc -ne 0 ] && [ $rc -ne 3 ]; then
    rm -f "$D/e2e/$tag.state" "$D/e2e/$tag.nodes.txt"; echo "== start $(date -u +%FT%TZ)" >> "$D/e2e/$tag.out.txt"
    QAP_NODE_TRACE="$D/e2e/$tag.nodes.txt" "${BIN:-./bnbdrv}" "${common[@]}" -u 48818 -F "$node" ../qaplib/wil50t.dat >> "$D/e2e/$tag.out.txt" 2>&1; rc=$?
  fi
  echo "$tag exit $rc $(grep -E "^ *(Nodes:|Total Time)" "$D/e2e/$tag.out.txt" | tail -2 | tr -s ' ' | tr '\n' ' ')$(date -u +%FT%TZ)" >> "$D/e2e/done.txt"
}
export -f one; export D CAP
awk '{print $1}' "${LIST:-$D/e2e/list.txt}" | xargs -P "${P:-4}" -L 1 bash -c 'one $0'
echo "${MARK:-all} exit 0 $(date -u +%FT%TZ)" >> "$D/e2e/done.txt"

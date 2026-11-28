#!/bin/bash
# d2/roots.sh: only the first bound of each child in LIST (default kids/roots.txt: the children of c9 and c49 at
# 21:1,45:0 that kids.sh did not solve): the child's own QPB, DNN and cut-phase bound from a cold start under the
# live run's recipe, stopping there (-d 3). The firing read each child after 150 iterations; this is where its
# bound ends. One line a run in kids/roots/done.txt; the bounds are in kids/roots/TAG.nodes.txt. P at a time.
set -uo pipefail
D=$(cd "$(dirname "$0")"; pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
one() {
  local node=$1 tag; tag=$(echo "$node" | tr ':,' '-_')
  grep -q "^$tag " "$D/kids/roots/done.txt" 2>/dev/null && return
  rm -f "$D/kids/roots/$tag.state" "$D/kids/roots/$tag.nodes.txt"
  (cd "$D/../../../latest" && QAP_NODE_TRACE="$D/kids/roots/$tag.nodes.txt" "${BIN:-./bnbdrv}" -p ../infra/phase1/recipes/wil50_d2r10_g150xl2_sb.par \
     -s SYM/wil50t.sym -u 48818 -F "$node" -d 3 -o "$D/kids/roots/$tag.state" ../qaplib/wil50t.dat > "$D/kids/roots/$tag.out.txt" 2>&1
   rc=$?; rm -f "$D/kids/roots/$tag.state"
   echo "$tag exit $rc $(head -1 "$D/kids/roots/$tag.nodes.txt" 2>/dev/null | cut -d' ' -f4-) $(date -u +%FT%TZ)" >> "$D/kids/roots/done.txt")
}
export -f one; export D
awk '{print $1}' "${LIST:-$D/kids/roots.txt}" | xargs -P "${P:-4}" -L 1 bash -c 'one $0'
echo "${MARK:-all} exit 0 $(date -u +%FT%TZ)" >> "$D/kids/roots/done.txt"

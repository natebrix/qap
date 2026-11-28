#!/bin/bash
# usage: d4.sh core name [ENV=val ...]   one arm of the depth-4 warm-child comparison; skips a finished arm
S=$(cd "$(dirname "$0")" && pwd); core=$1; name=$2; shift 2
cd /home/user/qap/latest
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
[ -f $S/d4_$name.done ] && exit 0
env "$@" taskset -c $core ./dnntest -T 1 -p ../infra/phase1/recipes/wil50_d2r10_g150xl2.par -u 48816 -v -v -Q b \
  -x 18:43,11:29,46:44 -K "0:0;0:7;0:14;0:21;0:28;0:35;0:42;0:49" ../qaplib/wil50.dat > $S/d4_$name.log 2>&1 && touch $S/d4_$name.done

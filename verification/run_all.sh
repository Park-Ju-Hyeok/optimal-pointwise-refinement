#!/usr/bin/env bash
# Runs every verification script that needs only mpmath + sympy (no python-flint).
# Logs go to verification/logs/.  Total ~6 minutes.
set -u
cd "$(dirname "$0")/code"; mkdir -p ../logs
{ date -u +%FT%TZ; python3 --version
  python3 -c "import mpmath,sympy;print('mpmath',mpmath.__version__,'sympy',sympy.__version__)"
  python3 -c "import flint;print('python-flint',flint.__version__)" 2>&1 | tail -1; } | tee ../logs/environment.txt
run() { n=$(echo "$*" | tr ' .' '__'); echo "== $*"; ( time python3 "$@" ) > "../logs/$n.log" 2>&1; echo "   exit=$?"; }
run run_C_all.py              # C1 + C2' (body 4439, tail 340, N0 boxes)
run verify_C1_tail.py         # C1 tail condition L(Q) > 1.352
run verify13_coverage.py      # exact-rational tiling of (2,alpha) x (0,1)
run verify_Qg_identity.py     # s^3 W = Q - g identity
run crosscheck_iv_near_alpha.py
run verify_Np.py xcheck
run verify_fill.py c          # d_r d_delta^2 Delta > 0 (10229 boxes, ~50 s)
run verify_fill.py mid        # W > 0 on p in [3,4]
for m in c q2 cbar z mid dp dir0 dir1 dir2 dir3; do   # alpha<=p<3 and 3<p<4 regions (~4 min total)
  run verify_v7_dyadic.py $m
done
# Need python-flint (Arb):  verify13_exact.py, verify_p2_tail.py, verify_derivatives.py

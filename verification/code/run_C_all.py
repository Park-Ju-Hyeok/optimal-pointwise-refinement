"""v7 F절 검증 일괄 실행: C1 (K0 최솟점 가두기), C2' (d_q K_q >= rho0 D'(q)).  rho0 = RNUM/1e6 (기본 0.974677).
필요 파일: verify_C1.py, verify_C2.py, verify_C2mv.py (같은 디렉터리).  mpmath, sympy.
"""
import math, time, runpy
import verify_C2 as C, verify_C2mv as M
dn=lambda x: math.nextafter(x,-math.inf); up=lambda x: math.nextafter(x,math.inf)
print("== C2' derivative cross-checks"); C.crosscheck(); M.cross()
t0=time.time(); print("== C2' main (mean-value form):", M.main(2.0,up(2.54539),dn(0.1),up(0.999),maxbox=4_000_000), f"{time.time()-t0:.1f}s")
print("== C2' tail t<=0.002:", C.tail(2.0,up(2.54539)), "p-boxes")
print("== C1:"); runpy.run_path("verify_C1.py", run_name="__main__")

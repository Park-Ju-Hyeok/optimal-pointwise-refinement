"""조각 (a)(c)(d) 보충 검증. 사용법: python3 verify_fill.py [a|c|mid|all]  (verify_Np.py 와 같은 폴더)
 a   : 7.A의 해석적 하한 N >= s^3 L 및 L>0 수치 점검 (증명은 보고서 본문)
 c   : Δ''의 r-미분 ∂_r∂_δ²Δ > 0 을 (δ,r)∈[0,0.7]x[0,1] 에서 구간산술로 검증
 mid : p∈[3,4], s∈[0.05,0.6] 에서 W=∂_pN/(s^3(1-s)^2)>0 구간산술
"""
import sys, sympy as sp
from mpmath import iv, mp, mpf
from verify_Np import check_box
d, r = sp.symbols('d r')
At = ((r+1)*d+1)*((2+d)**(r+3)-2*(1+d)**(r+3)-2**(r+3)+2) - (r+3)*(1+d)*d*((2+d)**(r+2)-2*(1+d)**(r+2))
Dl = At - 2*d**3*(1+d)
Q = sp.diff(Dl, d, 2, r, 1)
f = sp.lambdify((d, r), Q, modules=[{'log': iv.log, 'exp': iv.exp}, 'mpmath'])
def ok(d0, d1, r0, r1, k=0):
    v = f(iv.mpf([d0, d1]), iv.mpf([r0, r1]))
    if v.a > 0: return 1
    if k > 40: raise Exception(("FAIL", d0, d1, r0, r1))
    if d1-d0 >= r1-r0:
        m = (d0+d1)/2; return ok(d0, m, r0, r1, k+1)+ok(m, d1, r0, r1, k+1)
    m = (r0+r1)/2; return ok(d0, d1, r0, m, k+1)+ok(d0, d1, m, r1, k+1)
def run_a():
    mp.dps = 40
    for p in [3.0001, 3.01, 3.5, 4, 6, 20, 50]:
        for s in [1e-4, 1e-2, 0.05]:
            p_, s_ = mpf(p), mpf(s); rr = p_-3; B = 2**(p_-1)-1
            L = p_*(p_-1)/2 - B*s_**rr*(1+rr*(1-s_))
            print(p, s, "L>0:", L > 0)
def run_c():
    iv.dps = 30; print("boxes:", ok(0, 0.7, 0, 1))
def run_mid():
    for b in [(3,4,0.05,0.1),(3,4,0.1,0.3),(3,4,0.3,0.6)]: print(b, check_box(*b))
if __name__ == "__main__":
    w = sys.argv[1] if len(sys.argv) > 1 else "all"
    if w in ("a","all"): run_a()
    if w in ("c","all"): run_c()
    if w in ("mid","all"): run_mid()

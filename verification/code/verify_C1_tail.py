"""C1 tail condition (paper eq. tailC1):
   L(Q) = inf_{q in Q, 0<=tau<=t0} d_t d_q A(q,tau) - t0*ln(1/t0)/2  >  1.352  >  c2,
   Q = [2, 2.01], t0 = 0.002.   mpmath.iv, outward rounding.
Uses the same d_t d_q A lambdified in verify_C2.py.  Splits Q until each sub-box
satisfies L > THRESH.  Also reports L on the point q=2 and on Q as one box.
"""
import sys, time
from mpmath import iv, mpf
import verify_C2 as C
iv.dps = 40
THRESH = iv.mpf('1.352')
C2_HI = mpf('1.3511899')          # reported upper enclosure of c2 (verify_C1.py)
def Lbox(a, b, t0=0.002):
    Q = iv.mpf([a, b]); T = iv.mpf([0, t0])
    return C._f(Q, T).a - iv.mpf(t0) * iv.log(1 / iv.mpf(t0)) / 2
def cover(a, b, k=0, out=None, maxdepth=40):
    L = Lbox(a, b)
    if L > THRESH: out.append((a, b, L)); return
    assert k < maxdepth, ("FAIL", a, b, L)
    m = (a + b) / 2; cover(a, m, k + 1, out); cover(m, b, k + 1, out)
if __name__ == "__main__":
    t0 = time.time()
    print("L at q=2 (point):", Lbox(2.0, 2.0))
    print("L on Q=[2,2.01] as ONE box:", Lbox(2.0, 2.01))
    out = []; cover(2.0, 2.01, 0, out)
    worst = min(o[2] for o in out)
    print("sub-boxes:", len(out), " min L over sub-boxes >", worst)
    print("L(Q) > 1.352 :", worst > THRESH, "  and 1.352 > c2_hi =", C2_HI, ":", mpf('1.352') > C2_HI)
    print(f"{time.time()-t0:.1f}s")

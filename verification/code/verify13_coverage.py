# Exact-rational bookkeeping: the regions treated in section 13 tile (2, alpha) x (0,1) without gaps.
from fractions import Fraction as Fr
PHI = Fr(254539, 100000)       # rational upper bound for alpha (H(PHI)>0 is checked in verify13_exact.py alpha)
def chain(pts):                # consecutive boxes share endpoints exactly
    return list(zip(pts[:-1], pts[1:]))
def contiguous(boxes, lo, hi):
    assert boxes[0][0] == lo and boxes[-1][1] == hi
    assert all(boxes[i][1] == boxes[i+1][0] for i in range(len(boxes)-1))
    return len(boxes)
# ---- p-partitions used by the band / (c) checks
P_A  = chain([Fr(2), Fr(201, 100)])                                           # 13.8 band (V)
P_B1 = chain([Fr(201+i, 100) for i in range(5)])                              # 13.3 [2.01,2.05]
P_B2 = chain([Fr(205, 100)+Fr(i, 40) for i in range(13)])                     # 13.3 [2.05,2.35]
P_B3 = chain([Fr(235, 100), Fr(235, 100)+Fr(1, 40), Fr(240, 100)])            # 13.3 [2.35,2.40]
P_C  = chain([Fr(24, 10)+Fr(i, 40) for i in range(6)] + [PHI])                # 13.7 (c)
print("p-boxes: 13.8:", contiguous(P_A, Fr(2), Fr(201, 100)), " 13.3 B1:", contiguous(P_B1, Fr(201, 100), Fr(205, 100)),
      " B2:", contiguous(P_B2, Fr(205, 100), Fr(235, 100)), " B3:", contiguous(P_B3, Fr(235, 100), Fr(240, 100)),
      " 13.7(c):", contiguous(P_C, Fr(24, 10), PHI))
assert P_B2[0][0] == P_B1[-1][1] and P_B3[0][0] == P_B2[-1][1] and P_C[0][0] == P_B3[-1][1] and P_B1[0][0] == P_A[-1][1]
# ---- s-regions per p-range:  (0,1/20] by 13.4 ; [1/20,smax] by band ; [smax,1) by the tail with t0=1-smax
regions = {
  '(2,2.01]'   : dict(small=Fr(1, 20), band_max=Fr(99, 100),  tail_t0=Fr(1, 100)),
  '[2.01,2.35]': dict(small=Fr(1, 20), band_max=Fr(99, 100),  tail_t0=Fr(1, 100)),
  '[2.35,2.40]': dict(small=Fr(1, 20), band_max=Fr(199, 200), tail_t0=Fr(1, 200)),
  '[2.4,PHI]'  : dict(small=Fr(1, 20), band_max=Fr(19, 20),   tail_t0=Fr(1, 20)),
}
for k, r in regions.items():
    assert 1 - r['tail_t0'] == r['band_max'], k           # band and tail meet at the same exact rational
    print(f"{k:12s} s in (0,{r['small']}] [13.4] | [{r['small']},{r['band_max']}] [band] | [{r['band_max']},1) [tail t<={r['tail_t0']}]  -> exact, no gap")
assert Fr(2) < PHI and PHI < Fr(25454, 10000)             # 13.4 is proved for p<=2.5454 and PHI<2.5454
print("13.4 covers (2,2.5454] >= (2,PHI]; PHI > alpha by H(PHI)>0.  Coverage of (2,alpha)x(0,1) is gap-free.")

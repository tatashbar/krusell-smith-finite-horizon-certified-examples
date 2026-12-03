"""Next step 2: how the certified gap depends on the unemployment benefit rate nu (two-period economy).

Same model, distributions A, B, C and certificate as ks2_certify.py (read its docstring first); only nu changes
(the wage tax tau_z = nu u_z / (pi (1 - u_z)) changes with it, so aggregate labour income stays W L).
Pröhl (2018) reports his numerical method failing at nu = 0.65; den Haan et al. (2010) use nu = 0.15.

For each nu: certified rational brackets for K'(A), K'(B), K'(C) and certified lower bounds on the gaps.
Interval arithmetic at 40 digits (enough: brackets are ~1e-9 wide, enclosures ~1e-35).

Run:  python ks2_nu_sweep.py          (about 10 minutes; output saved as ks2_nu_sweep_output.txt)
"""
import sys, time
from fractions import Fraction as Fr
import ks2_certify as C
from ks2_model import PAR

C.ar.iv.dps = 40
NUS = [Fr(1, 100), Fr(5, 100), Fr(10, 100), Fr(15, 100), Fr(30, 100), Fr(45, 100), Fr(65, 100), Fr(80, 100)]

if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    K = Fr(40)
    print("nu     K'(A) bracket                      gap B-A (certified >=)   rel.     gap C-A (certified >=)   rel.    "
          "B: unemployed at 0 constrained?")
    for nu in NUS:
        t0 = time.time()
        P = dict(PAR); P['nu'] = nu
        res, gaps, status = C.certify_cases(K, P, guess=(Fr(10), Fr(30)), steps=34, ksteps=60, show=False)
        a, b = res[C.CASES[0][0]]
        gB, gC = gaps[C.CASES[1][0]], gaps[C.CASES[2][0]]
        stB = [s for e, k, (lo, hi, s) in status[C.CASES[1][0]] if e == 0 and k == 0][0]
        fmt = lambda g: ("not separated" if g is None else f"{float(g):+.6e}")
        rel = lambda g: ("" if g is None else f"{float(g / b) * 100:.4f}%")
        print(f"{float(nu):.2f}  [{float(a):.9f}, {float(b):.9f}]  {fmt(gB):>22s}  {rel(gB):>8s}  {fmt(gC):>22s}  {rel(gC):>8s}  "
              f"{stB}   ({time.time()-t0:.0f}s)")
        print(f"      exact lower bounds: B-A >= {gB}, C-A >= {gC}")
        sys.stdout.flush()

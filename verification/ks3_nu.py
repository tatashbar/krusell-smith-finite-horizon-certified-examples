"""Three-period certificate (ks3_certify.py) at another unemployment benefit rate nu.

Same model, distributions A, B, C and certificate as ks3_certify.py (read its docstring and notes.md, "three
periods"); only nu changes, together with the wage tax tau_z = nu u_z / (pi (1 - u_z)) that finances it.
The floating-point exploration step of ks3_certify.py is left out; everything printed here is certified.

Run:  python ks3_nu.py 1/100        (about 20 minutes; output saved as ks3_nu_<p>_output.txt, p = 100 nu)
"""
import sys, time
from fractions import Fraction as Fr
import ks3
from ks2_certify import dist, CASES
from ks2_model import PAR
from ks3_certify import q

if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    nu = Fr(sys.argv[1])
    P = dict(PAR); P['nu'] = nu
    K = Fr(40)
    print(f"nu = {nu} = {float(nu):.2f}  (all other parameters as in ks2_model.PAR)")
    boxes = {}
    for name, spec in CASES:
        t0 = time.time()
        atoms = dist(K, spec, P)
        box, inside = ks3.enclose_all_equilibria(P, atoms, K)
        assert inside, "S(B) not inside B: existence not certified"
        boxes[name] = box
        print(name)
        for lab, (a, b) in zip(("K1", "K2(g)", "K2(b)"), box):
            print(f"   CERTIFIED every equilibrium has {lab:5s} in [{float(a):.12f}, {float(b):.12f}]")
        print(f"   CERTIFIED S(B) inside B: an equilibrium exists in the box   ({time.time()-t0:.0f}s)")
        sys.stdout.flush()
    A = boxes[CASES[0][0]]
    for n, _ in CASES[1:]:
        B = boxes[n]
        for i, lab in enumerate(("K1", "K2(g)", "K2(b)")):
            if B[i][0] > A[i][1]:
                g = q(B[i][0]) - q(A[i][1])
                print(f"CERTIFIED: {lab}({n[0]}) - {lab}(A) >= {g} = {float(g):.6e}  ({float(g / q(A[i][1])) * 100:.4f}%)")
            elif A[i][0] > B[i][1]:
                g = q(A[i][0]) - q(B[i][1])
                print(f"CERTIFIED: {lab}(A) - {lab}({n[0]}) >= {g} = {float(g):.6e}")
            else:
                print(f"not separated: {lab}, {n[0]}")

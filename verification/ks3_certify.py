"""CERTIFICATE, three-period economy (ks3.py; read its docstring and notes.md "three periods" first).

Same distributions A, B, C as the two-period certificate (ks2_certify.CASES): K = 40, z0 = g, same employment
shares and same mean capital within each employment type.

For each distribution:
  1. (exploration, floating point) the equilibrium X = (K1, K2(g), K2(b)) by fixed-point iteration, and the
     Jacobian of Phi = S - X at it (recorded only as information for ideas.md, idea 3);
  2. (certified) an a-priori box containing EVERY equilibrium (ks3.apriori_box; bounds proved in notes.md);
  3. (certified) the interval iteration B <- B cap S(B), which keeps every equilibrium; the final box therefore
     contains every equilibrium;
  4. (certified) S(B) inside B for the final box, so by Brouwer's theorem an equilibrium exists in it.
Then: if the final K1-intervals of A and B (or A and C) are disjoint, EVERY equilibrium of B has a larger K1 than
EVERY equilibrium of A, by at least the printed rational.  (Uniqueness is not claimed for three periods; it is not
needed for this statement.)

Run:  python ks3_certify.py        (about 20 minutes; output saved as ks3_certify_output.txt)
"""
import sys, time
from fractions import Fraction as Fr
import ks3
from ks3 import mpf
from ks2_certify import dist, CASES
from ks2_model import PAR


def q(x):
    """exact Fraction of an mpf."""
    from mpmath.libmp import to_rational
    p, r = to_rational(x._mpf_)
    return Fr(int(p), int(r))


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    K = Fr(40)
    boxes = {}
    for name, spec in CASES:
        t0 = time.time()
        atoms = dist(K, spec)
        X, err = ks3.f_equilibrium(PAR, atoms, float(K))
        J = ks3.f_jacobian(PAR, atoms, float(K), X)
        print(f"{name}\n   [float, exploration] X = {X}  (fixed-point residual {err:.1e})")
        print("   [float, exploration] Jacobian of S - X:", [[round(v, 5) for v in row] for row in J])
        box, inside = ks3.enclose_all_equilibria(PAR, atoms, K)
        assert inside, "S(B) not inside B: existence not certified"
        boxes[name] = box
        for lab, (a, b) in zip(("K1", "K2(g)", "K2(b)"), box):
            print(f"   CERTIFIED every equilibrium has {lab:5s} in [{float(a):.12f}, {float(b):.12f}]")
        print(f"   CERTIFIED S(B) inside B: an equilibrium exists in the box   ({time.time()-t0:.0f}s)")
        sys.stdout.flush()
    A = boxes[CASES[0][0]]
    for n, _ in CASES[1:]:
        B = boxes[n]
        for i, lab in enumerate(("K1", "K2(g)", "K2(b)")):
            if B[i][0] > A[i][1]:
                print(f"CERTIFIED: {lab}({n}) - {lab}(A) >= {q(B[i][0]) - q(A[i][1])} = {float(q(B[i][0]) - q(A[i][1])):.6e} "
                      f"(every equilibrium vs every equilibrium)")
            elif A[i][0] > B[i][1]:
                print(f"CERTIFIED: {lab}(A) - {lab}({n}) >= {q(A[i][0]) - q(B[i][1])} = {float(q(A[i][0]) - q(B[i][1])):.6e} "
                      f"(every equilibrium vs every equilibrium)")
            else:
                print(f"not separated: {lab}, {n}")

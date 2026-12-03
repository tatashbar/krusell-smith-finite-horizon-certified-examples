# Second reading of the three-period Krusell-Smith example.  Written from the model description in notes.md,
# without ks3.py / ks3_certify.py / ks3_nu.py.  Standard library only.
# Arithmetic: every number is an integer in units of 10^-27 with explicit downward / upward rounding; the only
# irrational numbers, x^(9/25), are enclosed by an exact integer 25th root.  No floating point decides anything.
#
# Monotonicity facts used (checked by hand in the report):
#   (M1) t=1 saving k2(m; a) (a_s = y2_s / R2_s) is non-decreasing in cash m with slope < 1 and non-increasing in
#        each a_s; each a_s is increasing in K2.  So c1 = m - k2 is increasing in m and non-decreasing in K2.
#   (M2) t=0 saving k1_i(X) is non-increasing in every component of X = (K1, K2(g), K2(b)).
#   (M3) the Euler residuals G1(k) and G0(k) are increasing in k.
# Consequences used:  k1_i(X_hi) <= k1_i(X) <= k1_i(X_lo) on a box [X_lo, X_hi];  the lower end of k2 over a box is
# k2(m_lo; a(K2_hi)) and the upper end is k2(m_hi; a(K2_lo)).
import sys, time
from fractions import Fraction as F

SC = 10 ** 27
TOL = 10 ** 11                           # 10^-16 in grid units
D = 40
def dn(q): q = F(q); return (q.numerator * SC) // q.denominator          # floor to the grid
def up(q): q = F(q); return -((-q.numerator * SC) // q.denominator)       # ceiling to the grid
def fr(n): return F(n, SC)

beta, delta, alpha = F(99, 100), F(1, 40), F(9, 25)
A = {'g': F(101, 100), 'b': F(99, 100)}
u = {'g': F(4, 100), 'b': F(10, 100)}
pi_ = F(10, 9)
STAY = F(7, 8)
K0 = F(40)

def iroot(N, n):
    if N < 2: return N
    r = 1 << ((N.bit_length() + n - 1) // n)
    while True:
        s = ((n - 1) * r + N // r ** (n - 1)) // n
        if s >= r: break
        r = s
    while r ** n > N: r -= 1
    while (r + 1) ** n <= N: r += 1
    return r
_pw = {}
def pow_alpha(x):                       # Fractions lo <= x^(9/25) <= hi
    x = F(x)
    if x not in _pw:
        N = (x.numerator ** 9 * 10 ** (25 * D)) // x.denominator ** 9
        r = iroot(N, 25)
        _pw[x] = (F(r, 10 ** D), F(r + 1, 10 ** D))
    return _pw[x]

class Model:
    def __init__(self, nu):
        self.nu = F(nu)
        self.L = {z: pi_ * (1 - u[z]) for z in 'gb'}
        self.share = {(z, 1): pi_ - self.nu * u[z] / (1 - u[z]) for z in 'gb'}
        self.share.update({(z, 0): self.nu for z in 'gb'})
        for z in 'gb':                  # the tax finances the benefit: aggregate labour income is W L
            assert (1 - u[z]) * self.share[(z, 1)] + u[z] * self.share[(z, 0)] == self.L[z]
            assert self.share[(z, 1)] > 0 and self.share[(z, 0)] > 0
        self._pr = {}
    def prices(self, z, K):
        """exact K (Fraction) -> scaled-integer enclosures (Rlo, Rhi) of the gross return, {e: (ylo, yhi)} of labour income"""
        key = (z, K)
        if key not in self._pr:
            x = F(K) / self.L[z]
            plo, phi = pow_alpha(x)
            R = (dn(1 - delta + alpha * A[z] * plo / x), up(1 - delta + alpha * A[z] * phi / x))
            y = {e: (dn((1 - alpha) * A[z] * plo * self.share[(z, e)]), up((1 - alpha) * A[z] * phi * self.share[(z, e)])) for e in (0, 1)}
            self._pr[key] = (R, y)
        return self._pr[key]
    def output(self, z, K):             # upper bound of A K^alpha L^(1-alpha), a Fraction
        x = F(K) / self.L[z]
        return self.L[z] * A[z] * pow_alpha(x)[1]
    def a_list(self, z1, K2):
        """t=1 in state z1 with exact K2: list of (weight beta*p_s as Fraction, a_lo, a_hi), a_s = y2_s / R2_s"""
        out = []
        for z2 in 'gb':
            pz = STAY if z2 == z1 else 1 - STAY
            R, y = self.prices(z2, K2)
            for e in (1, 0):
                pe = 1 - u[z2] if e == 1 else u[z2]
                out.append((beta * pz * pe, (y[e][0] * SC) // R[1], -((-y[e][1] * SC) // R[0])))
        return out

def coef(c, d, down):                   # c / (d / SC) on the grid, c a positive Fraction, d a positive grid integer
    num = c.numerator * SC * SC; den = c.denominator * d
    return num // den if down else -((-num) // den)

def G1_up(k, m, al):                    # upper bound of 1/(m-k) - sum c_s/(k+a_s): use a upper ends
    return -((-SC * SC) // (m - k)) - sum(coef(c, k + ahi, True) for c, alo, ahi in al)
def G1_dn(k, m, al):
    return (SC * SC) // (m - k) - sum(coef(c, k + alo, False) for c, alo, ahi in al)

def root_bracket(f_up, f_dn, top):
    """f increasing in k on [0, top).  Returns grid integers (L, U) with L <= root <= U (root := 0 if f(0) >= 0).
    Only the certified signs f_up(L) < 0 (or L = 0) and f_dn(U) > 0 (or U = 0 with f_dn(0) >= 0) are trusted."""
    if f_dn(0) >= 0:
        return 0, 0
    lo, hi = 0, top - 1
    assert f_dn(hi) > 0
    L_ok = f_up(0) < 0
    for _ in range(46):                 # coarse bisection on the upper evaluation
        mid = (lo + hi) // 2
        if f_up(mid) < 0: lo = mid; L_ok = True
        else: hi = mid
    a_, b_ = lo, hi                     # secant refinement (not trusted)
    fa, fb = f_up(a_), f_up(b_)
    for _ in range(8):
        if fb == fa: break
        c_ = b_ - fb * (b_ - a_) // (fb - fa)
        c_ = min(max(c_, 0), top - 1)
        a_, fa, b_, fb = b_, fb, c_, f_up(c_)
        if abs(b_ - a_) <= 2: break
    g = b_
    dlt = 1000
    while True:                         # verified bracket around the guess
        L = max(0, g - dlt); U = min(top - 1, g + dlt)
        okL = (L == 0) or f_up(L) < 0
        okU = f_dn(U) > 0
        if okL and okU: return L, U
        dlt *= 100
        assert dlt <= 100 * top         # not reached: with dlt >= top the bracket is [0, top-1], certified above

def k2_lower(M, m, al):                 # L <= k2(m'; a') for all m' >= m, a' <= a_hi
    return root_bracket(lambda k: G1_up(k, m, al), lambda k: G1_dn(k, m, al), m)[0]
def k2_upper(M, m, al):                 # U >= k2(m'; a') for all m' <= m, a' >= a_lo
    return root_bracket(lambda k: G1_up(k, m, al), lambda k: G1_dn(k, m, al), m)[1]

def k1_bracket_at(M, m0, X):
    """exact point X = (K1, K2g, K2b) (Fractions); m0 = (lo, hi) grid enclosure of t=0 cash.
    Returns (L, U) grid integers with L <= k1(X) <= U."""
    K1 = X[0]
    st = []
    for z1, K2 in (('g', X[1]), ('b', X[2])):
        pz = STAY if z1 == 'g' else 1 - STAY
        R, y = M.prices(z1, K1)
        al = M.a_list(z1, K2)
        for e in (1, 0):
            pe = 1 - u[z1] if e == 1 else u[z1]
            st.append((beta * pz * pe, R, y[e], al))
    def parts(k):
        res = []
        for c, R, y, al in st:
            m1lo = (R[0] * k) // SC + y[0]; m1hi = -((-R[1] * k) // SC) + y[1]
            c1hi = m1hi - k2_lower(M, m1hi, al)     # c1 increasing in m and in a
            c1lo = m1lo - k2_upper(M, m1lo, al)
            res.append((c, R, c1lo, c1hi))
        return res
    def G0_up(k):
        return -((-SC * SC) // (m0[0] - k)) - sum((c.numerator * R[0] * SC) // (c.denominator * c1hi) for c, R, c1lo, c1hi in parts(k))
    def G0_dn(k):
        return (SC * SC) // (m0[1] - k) - sum(-((-c.numerator * R[1] * SC) // (c.denominator * c1lo)) for c, R, c1lo, c1hi in parts(k))
    return root_bracket(G0_up, G0_dn, m0[0])

def S_enclosure(M, atoms, m0s, B):
    """B = [(lo, hi)] * 3 grid integers.  Returns the enclosure of S over B, and the k1 brackets."""
    Xlo = tuple(fr(b[0]) for b in B); Xhi = tuple(fr(b[1]) for b in B)
    k1 = []
    for (w, k, e), m0 in zip(atoms, m0s):
        L = k1_bracket_at(M, m0, Xhi)[0]            # (M2): k1 is smallest at the upper corner
        U = k1_bracket_at(M, m0, Xlo)[1]
        assert L <= U
        k1.append((L, U))
    S1 = (sum(w * fr(b[0]) for (w, k, e), b in zip(atoms, k1)), sum(w * fr(b[1]) for (w, k, e), b in zip(atoms, k1)))
    out = [(dn(S1[0]), up(S1[1]))]
    for zi, z in ((1, 'g'), (2, 'b')):
        Rlo = M.prices(z, Xhi[0])[0][0]; Rhi = M.prices(z, Xlo[0])[0][1]       # return falls with K1
        ylo = M.prices(z, Xlo[0])[1]; yhi = M.prices(z, Xhi[0])[1]             # labour income rises with K1
        al_for_lower = M.a_list(z, Xhi[zi]); al_for_upper = M.a_list(z, Xlo[zi])
        lo = hi = F(0)
        for (w, k, e0), (L, U) in zip(atoms, k1):
            for e in (1, 0):
                pe = 1 - u[z] if e == 1 else u[z]
                m1lo = (Rlo * L) // SC + ylo[e][0]; m1hi = -((-Rhi * U) // SC) + yhi[e][1]
                lo += w * pe * fr(k2_lower(M, m1lo, al_for_lower))
                hi += w * pe * fr(k2_upper(M, m1hi, al_for_upper))
        out.append((dn(lo), up(hi)))
    return out, k1

def dist(spec):
    return [(sh * f, mult * K0, e) for e, sh in ((1, 1 - u['g']), (0, u['g'])) for f, mult in spec]
CASES = {'A': [(F(1), F(1))], 'B': [(F(3, 10), F(0)), (F(7, 10), F(10, 7))], 'C': [(F(1, 2), F(1, 2)), (F(1, 2), F(3, 2))]}

def certify(nu, name, log):
    M = Model(nu)
    atoms = dist(CASES[name])
    assert sum(w for w, k, e in atoms) == 1 and sum(w * k for w, k, e in atoms) == K0
    R0, y0 = M.prices('g', K0)
    m0s = [((R0[0] * dn(k)) // SC + y0[e][0], -((-R0[1] * up(k)) // SC) + y0[e][1]) for w, k, e in atoms]
    # a-priori box: every equilibrium has K1 < U1 (k1 < m0), K2(z) < U2(z) (k2 < m1, aggregate cash at t=1 is
    # (1-delta) K1 + output), K1 >= S1(U) by (M2), and K2(z) >= lower enclosure of S2 on [L1, U1] x {U2}.
    U1 = F(up(sum(w * fr(m[1]) for (w, k, e), m in zip(atoms, m0s))) // 10 ** 21 + 1, 10 ** 6)
    U2 = {z: F(up((1 - delta) * U1 + M.output(z, U1)) // 10 ** 21 + 1, 10 ** 6) for z in 'gb'}
    Xmax = (U1, U2['g'], U2['b'])
    Li = [k1_bracket_at(M, m0, Xmax)[0] for m0 in m0s]
    L1 = dn(sum(w * fr(l) for (w, k, e), l in zip(atoms, Li)))
    assert L1 > 0
    B = [(L1, dn(U1)), (1, dn(U2['g'])), (1, dn(U2['b']))]
    # lower ends for K2: S2 is non-increasing in K2, so evaluate at K2 = U2 with K1 in [L1, U1]
    for zi, z in ((1, 'g'), (2, 'b')):
        Rlo = M.prices(z, U1)[0][0]; ylo = M.prices(z, fr(L1))[1]
        al = M.a_list(z, U2[z]); lo = F(0)
        for (w, k, e0), l in zip(atoms, Li):
            for e in (1, 0):
                pe = 1 - u[z] if e == 1 else u[z]
                lo += w * pe * fr(k2_lower(M, (Rlo * l) // SC + ylo[e][0], al))
        assert lo > 0
        B[zi] = (dn(lo), B[zi][1])
    log("  a-priori box: " + "  ".join("[%.6f, %.6f]" % (b[0] / SC, b[1] / SC) for b in B))
    inside = False
    for it in range(1, 40):
        Sb, k1 = S_enclosure(M, atoms, m0s, B)
        inside = all(s[0] >= b[0] and s[1] <= b[1] for s, b in zip(Sb, B))
        newB = [(max(s[0], b[0]), min(s[1], b[1])) for s, b in zip(Sb, B)]
        assert all(b[0] <= b[1] for b in newB), "empty intersection: no equilibrium in the box"
        w_old = max(b[1] - b[0] for b in B); w_new = max(b[1] - b[0] for b in newB)
        log("  step %2d: widths %s  S(B) inside B: %s" % (it, " ".join("%.2e" % ((b[1] - b[0]) / SC) for b in newB), inside))
        if inside and w_old <= TOL:      # stop at the first box narrower than TOL that S maps into itself
            break
        B = newB
    assert inside and max(b[1] - b[0] for b in B) <= TOL, "S(B) inside B not certified"
    return B, k1, atoms

if __name__ == '__main__':
    nu = F(sys.argv[1]) if len(sys.argv) > 1 else F(15, 100)
    def log(s): print(s); sys.stdout.flush()
    log("Three-period economy, own certifier; benefit rate nu = %s" % nu)
    res = {}
    for name in 'ABC':
        t0 = time.time(); log("Distribution %s" % name)
        B, k1, atoms = certify(nu, name, log)
        res[name] = B
        log("  FINAL box (every equilibrium lies in it; S(B) inside B, so one exists): (%.0f s)" % (time.time() - t0))
        for lab, b in zip(("K1   ", "K2(g)", "K2(b)"), B):
            log("    %s in [%s, %s]" % (lab, str(F(b[0], SC).limit_denominator(10**30).__float__().__format__('.15f')), format(b[1] / SC, '.15f')))
            log("       exact ends: %d/10^27, %d/10^27" % (b[0], b[1]))
        for (w, k, e), br in zip(atoms, k1):
            log("    k1 of the agents with e0=%d, k=%8.4f: [%.12f, %.12f]" % (e, float(k), br[0] / SC, br[1] / SC))
    log("Certified gaps (every equilibrium against every equilibrium):")
    for n in 'BC':
        for i, lab in enumerate(("K1", "K2(g)", "K2(b)")):
            gap = res[n][i][0] - res['A'][i][1]
            assert gap > 0
            log("  %s: %s - A >= %d/10^27 = %.6e   (relative to A: %.4f%%)" % (lab, n, gap, gap / SC, 100 * gap / res['A'][i][1]))
    log("ALL CHECKS PASSED")

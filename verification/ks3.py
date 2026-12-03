"""Three-period Krusell-Smith economy with a continuum of agents (next step 1 of target 2).

MODEL.  The two-period economy of ks2_model.py (read its docstring and notes.md) with one more period:
  * periods t = 0, 1, 2; z0 = g known; P(z1 = g) = 7/8; z2 given z1 stays the same with probability 7/8;
  * employment at t = 1 and t = 2 drawn i.i.d. across agents given the aggregate state (no persistence);
  * same firm, labour income, benefit and tax as ks2_model; same parameters (ks2_model.PAR);
  * an agent maximises log c0 + beta E log c1 + beta^2 E log c2 with k1, k2 >= 0; at t = 2 all is consumed.
  * Unknowns: X = (K1, K2(g), K2(b)), aggregate capital at t = 1 and at t = 2 after each z1.
    Equilibrium:  K1 = sum_i w_i k1_i(X),   K2(z) = sum_i w_i sum_e P(e | z) k2(m1_{i,z,e}; K2(z)).

DECISIONS GIVEN X (proved facts used by the certificate; see notes.md, "three periods"):
  * t = 1 is the two-period problem: k2(m; K2) = 0 if m <= M(0), else the root of
    G1(k) = 1/(m - k) - beta sum_s p_s/(k + a_s),  a_s = y2_s / R2~_s.
    k2 is continuous, non-decreasing in m with slope in [0, 1), and non-increasing in K2 (notes.md, two-period
    uniqueness argument, steps 2-3).  Hence c1 = m - k2(m) is increasing in m and non-decreasing in K2.
  * t = 0: G0(k1) = 1/(m0 - k1) - beta E[ R1~ / c1(R1~ k1 + y1) ] is strictly increasing in k1 (c1 increasing in m1),
    and the problem is strictly concave (V1 concave), so k1 = 0 if G0(0) >= 0, else the root of G0.

This file has two halves: floating point (EXPLORATION: finding X) and interval arithmetic (CERTIFICATE).
"""
from fractions import Fraction as Fr
from ks2_model import PAR, labour_share

PSTAY = Fr(7, 8)          # P(z2 = z1)


def states1(P):
    """(prob, z1, e1) at t = 1 given z0 = g."""
    out = []
    for z1, pz in (('g', P['pgg']), ('b', 1 - P['pgg'])):
        u = P['u'][z1]
        out += [(pz * (1 - u), z1, 1), (pz * u, z1, 0)]
    return out


def states2(P, z1):
    """(prob, z2, e2) at t = 2 given z1."""
    out = []
    for z2 in ('g', 'b'):
        pz = PSTAY if z2 == z1 else 1 - PSTAY
        u = P['u'][z2]
        out += [(pz * (1 - u), z2, 1), (pz * u, z2, 0)]
    return out


# ------------------------------------------------------------------ floating point (exploration only)
def fprices(P, z, K):
    al = float(P['alpha']); L = float(P['pi'] * (1 - P['u'][z])); A = float(P['A'][z])
    return 1 - float(P['delta']) + al * A * (K / L) ** (al - 1), (1 - al) * A * (K / L) ** al


def f_alist(P, z1, K2):
    out = []
    for p, z2, e2 in states2(P, z1):
        Rt, W = fprices(P, z2, K2)
        out.append((float(p), W * float(labour_share(P, z2, e2)) / Rt))
    return out


def f_k2(P, m, alist, steps=80):
    b = float(P['beta'])
    G = lambda k: 1 / (m - k) - b * sum(p / (k + a) for p, a in alist)
    if G(0.0) >= 0:
        return 0.0
    lo, hi = 0.0, m * (1 - 1e-14)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if G(mid) < 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2


def f_k1(P, m0, X, steps=70):
    K1, K2 = X[0], {'g': X[1], 'b': X[2]}
    b = float(P['beta'])
    al = {z: f_alist(P, z, K2[z]) for z in ('g', 'b')}
    terms = []
    for p, z1, e1 in states1(P):
        Rt, W = fprices(P, z1, K1)
        terms.append((float(p), Rt, W * float(labour_share(P, z1, e1)), al[z1]))
    def G(k):
        s = 0.0
        for p, Rt, y, alist in terms:
            m1 = Rt * k + y
            s += p * Rt / (m1 - f_k2(P, m1, alist))
        return 1 / (m0 - k) - b * s
    if G(0.0) >= 0:
        return 0.0
    lo, hi = 0.0, m0 * (1 - 1e-14)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if G(mid) < 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2


def f_cash0(P, k, e0, K):
    Rt, W = fprices(P, P['z0'], K)
    return Rt * k + W * float(labour_share(P, P['z0'], e0))


def f_supply(P, atoms, K, X):
    """aggregate saving S(X) = (sum k1, sum k2 | g, sum k2 | b) implied by prices X."""
    k1s = [(float(w), f_k1(P, f_cash0(P, float(k), e, float(K)), X)) for w, k, e in atoms]
    S1 = sum(w * k1 for w, k1 in k1s)
    S2 = {}
    for z1, K2 in (('g', X[1]), ('b', X[2])):
        Rt, W = fprices(P, z1, X[0]); alist = f_alist(P, z1, K2); u = float(P['u'][z1])
        S2[z1] = sum(w * sum(pe * f_k2(P, Rt * k1 + W * float(labour_share(P, z1, e1)), alist)
                             for pe, e1 in ((1 - u, 1), (u, 0))) for w, k1 in k1s)
    return [S1, S2['g'], S2['b']]


def f_equilibrium(P, atoms, K, X0=(20.4, 10.4, 10.4), tol=1e-12, it=200, verbose=False):
    """fixed-point iteration X <- S(X) (the cross effects are small, so it converges); EXPLORATION."""
    X = list(X0)
    for n in range(it):
        S = f_supply(P, atoms, K, X)
        err = max(abs(S[i] - X[i]) for i in range(3))
        if verbose: print(n, X, err)
        X = S
        if err < tol:
            break
    return X, err


def f_jacobian(P, atoms, K, X, h=1e-6):
    """Jacobian of Phi(X) = S(X) - X by central differences (EXPLORATION)."""
    J = []
    for i in range(3):
        Xp = list(X); Xm = list(X); Xp[i] += h; Xm[i] -= h
        Sp, Sm = f_supply(P, atoms, K, Xp), f_supply(P, atoms, K, Xm)
        J.append([(Sp[j] - Sm[j]) / (2 * h) - (1.0 if i == j else 0.0) for j in range(3)])
    return [[J[i][j] for i in range(3)] for j in range(3)]   # J[row j = equation][col i = variable]


# ------------------------------------------------------------------ interval arithmetic (certificate)
# Points (bisection variables, box faces) are exact binary mpf numbers; every function value is an mpmath
# interval, and only CERTAIN signs (x.a > 0 or x.b < 0) are used.
import mpmath
from mpmath import iv, mpf

DPS = 30


def set_dps(d):
    global DPS
    DPS = d; iv.dps = d; mpmath.mp.dps = d + 5


set_dps(DPS)


def qi(q):
    q = Fr(q)
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def LO(x):
    """exact lower end point (mpf) of an interval."""
    return mpf(x._mpi_[0])


def HI(x):
    """exact upper end point (mpf) of an interval."""
    return mpf(x._mpi_[1])


def pt(x):
    """degenerate interval at an exact mpf point."""
    return iv.mpf(x)


def iprices(P, z, K):
    """(R~, W) as intervals for an interval (or point) K; valid enclosures by interval arithmetic."""
    al = qi(P['alpha']); L = qi(P['pi'] * (1 - P['u'][z])); A = qi(P['A'][z])
    kl = K / L
    return 1 - qi(P['delta']) + al * A * iv.exp((al - 1) * iv.log(kl)), (1 - al) * A * iv.exp(al * iv.log(kl))


_alist_cache = {}


def i_alist(P, z1, K2):
    """[(p, a_s)] at t = 2 for a POINT K2 (mpf)."""
    key = (id(P), z1, K2, DPS)
    if key not in _alist_cache:
        out = []
        for p, z2, e2 in states2(P, z1):
            Rt, W = iprices(P, z2, pt(K2))
            out.append((qi(p), W * qi(labour_share(P, z2, e2)) / Rt))
        _alist_cache[key] = out
    return _alist_cache[key]


def i_k2_point(P, m, alist, steps=60):
    """rational-binary bracket (lo, hi) of k2 for a POINT cash m (mpf) and a point K2 (through alist)."""
    b = qi(P['beta']); mI = pt(m)
    def G(k):
        kI = pt(k)
        s = 0
        for p, a in alist:
            s = s + p / (kI + a)
        return 1 / (mI - kI) - b * s
    if G(mpf(0)).a > 0:
        return mpf(0), mpf(0)
    lo, hi = mpf(0), m * (1 - mpf(10) ** (-15))
    assert G(hi).a > 0
    for _ in range(steps):
        mid = (lo + hi) / 2
        g = G(mid)
        if g.b < 0: lo = mid
        elif g.a > 0: hi = mid
        else: break
    return lo, hi


def i_c1(P, m_iv, z1, K2lo, K2hi, steps=60):
    """enclosure [cmin, cmax] of c1 = m - k2(m; K2) for m in m_iv and K2 in [K2lo, K2hi], by monotonicity
    (c1 increasing in m, non-decreasing in K2)."""
    ma, mb = LO(m_iv), HI(m_iv)                   # exact end points
    lo_k_at_hi = i_k2_point(P, mb, i_alist(P, z1, K2hi), steps)[0]
    hi_k_at_lo = i_k2_point(P, ma, i_alist(P, z1, K2lo), steps)[1]
    cmin = LO(pt(ma) - pt(hi_k_at_lo))
    cmax = HI(pt(mb) - pt(lo_k_at_hi))
    # a-priori bounds that hold for every K2 > 0:  m/(1+beta) < c1 <= m  (k2 < beta m/(1+beta), since every a_s > 0)
    cmin = max(cmin, LO(pt(ma) / (1 + qi(P['beta']))))
    cmax = min(cmax, mb)
    return cmin, cmax


def i_k2_enc(P, m_iv, z1, K2lo, K2hi, steps=60):
    """enclosure [lo, hi] of k2(m; K2) over m in m_iv, K2 in [K2lo, K2hi] (k2 non-decreasing in m,
    non-increasing in K2)."""
    lo = i_k2_point(P, LO(m_iv), i_alist(P, z1, K2hi), steps)[0]
    hi = i_k2_point(P, HI(m_iv), i_alist(P, z1, K2lo), steps)[1]
    return lo, hi


def i_k1(P, m0_iv, box, steps=50):
    """bracket (lo, hi) of k1 valid for EVERY X in box = ((K1lo,K1hi),(K2glo,K2ghi),(K2blo,K2bhi))."""
    (K1lo, K1hi), K2 = box[0], {'g': box[1], 'b': box[2]}
    K1I = iv.mpf([K1lo, K1hi])
    b = qi(P['beta'])
    terms = []
    for p, z1, e1 in states1(P):
        Rt, W = iprices(P, z1, K1I)
        terms.append((qi(p), Rt, W * qi(labour_share(P, z1, e1)), z1))
    def G(k):
        kI = pt(k)
        s = 0
        for p, Rt, y, z1 in terms:
            m1 = Rt * kI + y
            cmin, cmax = i_c1(P, m1, z1, K2[z1][0], K2[z1][1])
            s = s + p * Rt / iv.mpf([cmin, cmax])
        return 1 / (m0_iv - kI) - b * s
    if G(mpf(0)).a > 0:
        return mpf(0), mpf(0)
    top = LO(m0_iv) * (1 - mpf(10) ** (-12))
    assert G(top).a > 0
    return two_sided(G, mpf(0), top, steps)


def two_sided(G, lo0, hi0, steps):
    """G increasing, G(hi0) > 0 certified.  Returns (lo, hi): lo = lo0 or a point with G(lo) < 0 certified,
    hi a point with G(hi) > 0 certified; so the root (or the constrained value lo0) lies in [lo, hi].  Two separate
    bisections, so an uncertain sign in the middle of a wide box does not stop the search."""
    # upper end: smallest point with certified G > 0
    a, b = lo0, hi0
    for _ in range(steps):
        mid = (a + b) / 2
        if G(mid).a > 0: b = mid
        else: a = mid
    hi = b
    # lower end: largest point with certified G < 0 (or lo0)
    a, b = lo0, hi
    if G(a).b < 0:
        for _ in range(steps):
            mid = (a + b) / 2
            if G(mid).b < 0: a = mid
            else: b = mid
    return a, hi


def i_S(P, atoms, K, box):
    """interval enclosure of S(X) = (sum_i w_i k1_i, aggregate k2 | g, aggregate k2 | b) over the box."""
    KI = qi(K)
    k1b = []
    for w, k, e in atoms:
        Rt0, W0 = iprices(P, P['z0'], KI)
        m0 = Rt0 * qi(k) + W0 * qi(labour_share(P, P['z0'], e))
        k1b.append((qi(w), i_k1(P, m0, box)))
    K1I = iv.mpf([box[0][0], box[0][1]])
    S1 = sum((w * iv.mpf([lo, hi]) for w, (lo, hi) in k1b), iv.mpf(0))
    out = [S1]
    for idx, z1 in ((1, 'g'), (2, 'b')):
        Rt, W = iprices(P, z1, K1I); u = qi(P['u'][z1])
        S = iv.mpf(0)
        for w, (lo, hi) in k1b:
            for pe, e1 in ((1 - u, 1), (u, 0)):
                m1 = Rt * iv.mpf([lo, hi]) + W * qi(labour_share(P, z1, e1))
                a, bb = i_k2_enc(P, m1, z1, box[idx][0], box[idx][1])
                S = S + w * pe * iv.mpf([a, bb])
        out.append(S)
    return out


def i_Phi(P, atoms, K, box):
    """interval enclosure of Phi(X) = S(X) - X over the box (used on faces in the Miranda test)."""
    S = i_S(P, atoms, K, box)
    return [S[i] - iv.mpf([box[i][0], box[i][1]]) for i in range(3)]


def miranda(P, atoms, K, center, r, verbose=False):
    """Poincare-Miranda test on the box center +- r (componentwise).  Phi is continuous; if for each i
    Phi_i > 0 on the face X_i = lo_i and Phi_i < 0 on the face X_i = hi_i (certified), Phi has a zero in the box.
    Returns (ok, box, face values)."""
    c = [mpf(x) for x in center]; rr = [mpf(x) for x in r]
    box = [(c[i] - rr[i], c[i] + rr[i]) for i in range(3)]
    ok, faces = True, []
    for i in range(3):
        for side in (0, 1):
            fb = list(box); fb[i] = (box[i][side], box[i][side])
            Phi_i = i_Phi(P, atoms, K, fb)[i]
            good = (Phi_i.a > 0) if side == 0 else (Phi_i.b < 0)
            faces.append((i, side, Phi_i, good))
            if verbose: print("   face", i, "lo" if side == 0 else "hi", Phi_i, "OK" if good else "FAIL", flush=True)
            ok = ok and good
    return ok, box, faces


def apriori_box(P, atoms, K, steps=50):
    """A box that contains EVERY equilibrium X (proof in notes.md, "three periods", a-priori bounds):
      K1 < U1 = mean cash at t = 0 (k1_i < m0_i);
      K1 > L1 = sum w_i L_i, where L_i is the root of the upper bound
            G0 <= Gh(k; K1) = 1/(m0 - k) - beta sum p / (k + y1/R1~)   (uses c1 <= m1),
         and Gh is increasing in K1 (y1/R1~ increases with K1), so evaluating at K1 = U1 bounds every K1 <= U1;
      K2(z) < U2(z) = (1 - delta) U1 + Y_z(U1): aggregate cash at t = 1 is (1-delta) K1 + Y_z(K1), increasing in K1,
         and k2 < m1;
      K2(z) > L2(z): aggregate k2 at its smallest (k1_i >= L_i, K1 in [L1, U1], K2 = U2(z)), by monotonicity of k2.
    """
    KI = qi(K); b = qi(P['beta'])
    m0s = []
    for w, k, e in atoms:
        Rt0, W0 = iprices(P, P['z0'], KI)
        m0s.append((qi(w), Rt0 * qi(k) + W0 * qi(labour_share(P, P['z0'], e))))
    U1 = HI(sum((w * m0 for w, m0 in m0s), iv.mpf(0)))
    terms = []
    for p, z1, e1 in states1(P):
        Rt, W = iprices(P, z1, pt(U1))
        terms.append((qi(p), W * qi(labour_share(P, z1, e1)) / Rt))
    Ls = []
    for w, m0 in m0s:
        def Gh(k):
            kI = pt(k)
            return 1 / (m0 - kI) - b * sum((p / (kI + a) for p, a in terms), iv.mpf(0))
        lo, hi = mpf(0), LO(m0) * (1 - mpf(10) ** (-12))
        if Gh(lo).a > 0:
            Ls.append(mpf(0)); continue
        for _ in range(steps):
            mid = (lo + hi) / 2
            g = Gh(mid)
            if g.b < 0: lo = mid
            elif g.a > 0: hi = mid
            else: break
        Ls.append(lo)
    L1 = LO(sum((w * pt(l) for (w, m0), l in zip(m0s, Ls)), iv.mpf(0)))
    box = [(L1, U1)]
    K1I = iv.mpf([L1, U1])
    for z1 in ('g', 'b'):
        Rt, W = iprices(P, z1, pt(U1))
        U2 = HI((1 - qi(P['delta'])) * pt(U1) + (Rt - 1 + qi(P['delta'])) * pt(U1) + W * qi(P['pi'] * (1 - P['u'][z1])))
        RtI, WI = iprices(P, z1, K1I); u = qi(P['u'][z1])
        S = iv.mpf(0)
        for (w, m0), l in zip(m0s, Ls):
            for pe, e1 in ((1 - u, 1), (u, 0)):
                m1 = RtI * pt(l) + WI * qi(labour_share(P, z1, e1))
                lo = i_k2_point(P, LO(m1), i_alist(P, z1, U2))[0]
                S = S + w * pe * pt(lo)
        box.append((LO(S), U2))
    return box


def enclose_all_equilibria(P, atoms, K, box=None, iters=60, tol=mpf(10) ** (-10), verbose=False):
    """Interval iteration B <- B cap S(B).  Every equilibrium in B satisfies X = S(X) in S(B), so it stays in the
    new box; hence every equilibrium lies in the final box.  If moreover S(B) is inside B (checked at the end),
    S maps B into itself and Brouwer's theorem gives an equilibrium in B."""
    if box is None:
        box = apriori_box(P, atoms, K)
    if verbose: print("   a-priori box:", [(float(a), float(b)) for a, b in box], flush=True)
    for n in range(iters):
        S = i_S(P, atoms, K, box)
        new = [(max(box[i][0], LO(S[i])), min(box[i][1], HI(S[i]))) for i in range(3)]
        assert all(a <= b for a, b in new), "empty box: no equilibrium (should not happen)"
        if verbose: print("   iter", n, "widths", [float(b - a) for a, b in new], flush=True)
        shrink = max(float((new[i][1] - new[i][0]) / (box[i][1] - box[i][0])) for i in range(3))
        box = new
        if max(b - a for a, b in box) < tol or shrink > 0.9:
            break
    S = i_S(P, atoms, K, box)
    inside = all(box[i][0] <= LO(S[i]) and HI(S[i]) <= box[i][1] for i in range(3))
    return box, inside

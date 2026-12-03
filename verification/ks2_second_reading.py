# Second reading of the two-period Krusell-Smith example.  Written independently of ks2_model.py / ks2_certify.py.
# Standard library only.  Every certified sign uses exact rational arithmetic (fractions); the only irrational
# numbers, x^(9/25), are enclosed between rationals by an exact integer 25th root.  Floats are used only to guess.
from fractions import Fraction as F
import math

beta, delta = F(99, 100), F(1, 40)
AL_P, AL_Q = 9, 25                                   # alpha = 9/25 = 0.36
alpha = F(AL_P, AL_Q)
A = {'g': F(101, 100), 'b': F(99, 100)}
u = {'g': F(4, 100), 'b': F(10, 100)}
pi_, nu = F(10, 9), F(15, 100)
z0, pg = 'g', F(7, 8)
D = 45                                               # decimal digits of the root enclosures

def iroot(N, n):                                     # floor of the n-th root of the integer N >= 0 (exact)
    if N < 2: return N
    r = 1 << ((N.bit_length() + n - 1) // n)         # r >= true root
    while True:
        s = ((n - 1) * r + N // r ** (n - 1)) // n
        if s >= r: break
        r = s
    while r ** n > N: r -= 1
    while (r + 1) ** n <= N: r += 1
    return r

def pow_alpha(x):                                    # rationals lo <= x^(9/25) <= hi, hi - lo = 10^-D
    x = F(x); assert x > 0
    N = (x.numerator ** AL_P * 10 ** (AL_Q * D)) // x.denominator ** AL_P
    r = iroot(N, AL_Q)                               # r <= 10^D x^(9/25) < r + 1
    return F(r, 10 ** D), F(r + 1, 10 ** D)

def L(z): return pi_ * (1 - u[z])
def share(z, e):                                     # labour income per unit of wage
    tau = nu * u[z] / (pi_ * (1 - u[z]))
    return pi_ * (1 - tau) if e == 1 else nu
for z in 'gb':                                       # the benefit is exactly financed by the tax
    assert (1 - u[z]) * share(z, 1) + u[z] * share(z, 0) == L(z)

def prices(z, K):                                    # ((Rgross_lo, Rgross_hi), (W_lo, W_hi)), all exact rationals
    x = F(K) / L(z)
    plo, phi = pow_alpha(x)
    R = (alpha * A[z] * plo / x, alpha * A[z] * phi / x)        # alpha A x^(alpha-1)
    W = ((1 - alpha) * A[z] * plo, (1 - alpha) * A[z] * phi)
    return (1 - delta + R[0], 1 - delta + R[1]), W

STATES = [(pz * (1 - u[z]) if e else pz * u[z], z, e) for z, pz in (('g', pg), ('b', 1 - pg)) for e in (1, 0)]
assert sum(p for p, _, _ in STATES) == 1

def cash(k, e0, K):
    Rg, W = prices(z0, K)
    return Rg[0] * k + W[0] * share(z0, e0), Rg[1] * k + W[1] * share(z0, e0)

def a_bounds(Kp):                                    # for each state: p and bounds of a = y1 / Rgross1
    out = []
    for p, z, e in STATES:
        Rg, W = prices(z, Kp)
        out.append((p, W[0] * share(z, e) / Rg[1], W[1] * share(z, e) / Rg[0]))
    return out

def G_bounds(m, k, ab):                              # Euler residual 1/(m-k) - beta sum p/(k+a): (lower, upper)
    assert m[0] - k > 0
    lo = 1 / (m[1] - k) - beta * sum(p / (k + alo) for p, alo, ahi in ab)
    hi = 1 / (m[0] - k) - beta * sum(p / (k + ahi) for p, alo, ahi in ab)
    return lo, hi

def G_float(m, k, ab):
    return 1.0 / (float(m[0]) - k) - float(beta) * sum(float(p) / (k + float(alo)) for p, alo, ahi in ab)

UNIT = 10 ** 30
def saving(m, Kp):
    """rationals lo <= k'(K') <= hi, plus status: 'zero' (certified at the limit), 'pos' (certified > 0), '?'."""
    ab = a_bounds(Kp)
    g0 = G_bounds(m, F(0), ab)
    if g0[0] > 0:
        return F(0), F(0), 'zero'
    status = 'pos' if g0[1] < 0 else '?'
    a_, b_ = 0.0, float(m[0]) * (1 - 1e-12)          # float guess of the root
    for _ in range(200):
        c_ = 0.5 * (a_ + b_)
        if G_float(m, c_, ab) < 0: a_ = c_
        else: b_ = c_
    nlo = max(0, int(a_ * UNIT) - UNIT // 10 ** 9)   # integers in units of 10^-30
    nhi = int(a_ * UNIT) + UNIT // 10 ** 9
    if not (G_bounds(m, F(nlo, UNIT), ab)[1] < 0): nlo = 0
    assert G_bounds(m, F(nhi, UNIT), ab)[0] > 0
    for _ in range(70):
        if nhi - nlo <= 1: break
        mid = (nlo + nhi) // 2
        gl, gh = G_bounds(m, F(mid, UNIT), ab)
        if gh < 0: nlo = mid
        elif gl > 0: nhi = mid
        else: break
    return F(nlo, UNIT), F(nhi, UNIT), status

def F_bounds(atoms, K, Kp):
    br = [(w, saving(cash(k, e, K), Kp)) for w, k, e in atoms]
    return sum(w * b[0] for w, b in br) - Kp, sum(w * b[1] for w, b in br) - Kp

def dist(K, spec):
    return [(sh * f, mult * K, e) for e, sh in ((1, 1 - u[z0]), (0, u[z0])) for f, mult in spec]

K = F(40)
CASES = {'A': [(F(1), F(1))],
         'B': [(F(3, 10), F(0)), (F(7, 10), F(10, 7))],
         'C': [(F(1, 2), F(1, 2)), (F(1, 2), F(3, 2))]}
# brackets printed by the audit's certifier (12 decimals); its end points are 15 + 10 j / 2^40 (40 bisections of [15,25])
PRINTED = {'A': ('20.414651061692', '20.414651061701'), 'B': ('20.446939677695', '20.446939677704'),
           'C': ('20.415639912908', '20.415639912917')}
def dyadic(s, up):
    t = (F(s) - 15) * 2 ** 40 / 10
    j = math.ceil(t) if up else math.floor(t)
    cands = [F(15) + F(10 * jj, 2 ** 40) for jj in (j - 1, j, j + 1)]
    return min(cands, key=lambda c: abs(c - F(s)))
END = {n: (dyadic(a, False), dyadic(b, True)) for n, (a, b) in PRINTED.items()}

print("1. Aggregates (exact)")
m_tot = None
for n, spec in CASES.items():
    at = dist(K, spec)
    assert sum(w for w, k, e in at) == 1 and sum(w * k for w, k, e in at) == K
    for e in (0, 1):
        we = sum(w for w, k, ee in at if ee == e)
        assert we == (1 - u[z0] if e else u[z0]) and sum(w * k for w, k, ee in at if ee == e) == K * we
    tot = sum(w * cash(k, e, K)[0] for w, k, e in at)            # aggregate cash is the same number in A, B, C
    m_tot = tot if m_tot is None else m_tot
    assert tot == m_tot
print("   total mass 1, aggregate capital 40, shares 96/4, mean capital 40 in each employment type, equal aggregate cash: OK")

print("2. The audit's brackets, re-certified with this program's arithmetic")
res = {}
for n, spec in CASES.items():
    at = dist(K, spec)
    a, b = END[n]
    assert b - a == F(10, 2 ** 40)
    Fa, Fb = F_bounds(at, K, a), F_bounds(at, K, b)
    assert Fa[0] > 0 and Fb[1] < 0
    res[n] = (a, b)
    print("   %s: F(%.12f) >= %.3e > 0 and F(%.12f) <= %.3e < 0   (enclosure widths %.1e, %.1e)"
          % (n, float(a), float(Fa[0]), float(b), float(Fb[1]), float(Fa[1] - Fa[0]), float(Fb[1] - Fb[0])))
gB, gC = res['B'][0] - res['A'][1], res['C'][0] - res['A'][1]
print("   K'(B) - K'(A) >", gB, "=", float(gB)); print("   K'(C) - K'(A) >", gC, "=", float(gC))
assert gB == F(17750854365, 549755813888) and gC == F(135906675, 137438953472)
print("   both equal the audit's rationals exactly")

print("3. My own brackets (own end points: 10^-15 grid) and gaps")
own = {}
for n, spec in CASES.items():
    at = dist(K, spec)
    lo, hi = F(15), F(25)
    assert F_bounds(at, K, lo)[0] > 0 and F_bounds(at, K, hi)[1] < 0
    lo_n, hi_n = 15 * 10 ** 15, 25 * 10 ** 15
    while hi_n - lo_n > 1:
        mid = (lo_n + hi_n) // 2
        fl, fh = F_bounds(at, K, F(mid, 10 ** 15))
        if fl > 0: lo_n = mid
        elif fh < 0: hi_n = mid
        else: break
    own[n] = (F(lo_n, 10 ** 15), F(hi_n, 10 ** 15))
    print("   %s: K' in (%s, %s)" % (n, str(lo_n)[:2] + '.' + str(lo_n)[2:], str(hi_n)[:2] + '.' + str(hi_n)[2:]))
    assert res[n][0] < own[n][1] and own[n][0] < res[n][1]       # consistent with the audit's bracket
for n in 'BC':
    lo_gap, hi_gap = own[n][0] - own['A'][1], own[n][1] - own['A'][0]
    print("   K'(%s) - K'(A) in (%.15f, %.15f); relative to K'(A): %.5f%%" % (n, float(lo_gap), float(hi_gap), 100 * float(lo_gap / own['A'][1])))
    assert lo_gap > 0

print("4. Who is at the borrowing limit at the equilibrium (signs of the Euler residual at k' = 0, bracket ends)")
for n in 'ABC':
    for w, k, e in dist(K, CASES[n]):
        m = cash(k, e, K)
        s_lo = saving(m, own[n][0]); s_hi = saving(m, own[n][1])
        st = 'at the limit (k\' = 0)' if s_lo[2] == 'zero' else ('saves > 0' if s_hi[2] == 'pos' else 'undecided')
        print("   %s e0=%d k=%8.4f cash=%9.5f  k' in [%.12f, %.12f]  %s" % (n, e, float(k), float(m[0]), float(s_hi[0]), float(s_lo[1]), st))

print("5. Uniqueness, sanity check on a grid only (the proof is analytical): lower bounds of F for case B decrease in K'")
atB = dist(K, CASES['B'])
grid = [F(j, 2) for j in range(1, 161)]                          # K' = 0.5 ... 80
vals = [float(F_bounds(atB, K, kp)[0]) for kp in grid]
assert all(v1 > v2 for v1, v2 in zip(vals, vals[1:]))
print("   F(0.5) = %.4f, F(20) = %.4f, F(21) = %.4f, F(80) = %.4f; strictly decreasing on the grid" % (vals[0], vals[39], vals[41], vals[-1]))
print("ALL CHECKS PASSED")

"""CERTIFICATE for target 2: in a two-period Krusell-Smith economy with a continuum of agents, three initial
wealth distributions with the same aggregate capital K, the same aggregate shock and the same employment shares
(and even the same mean capital within each employment type) have different equilibrium next-period capital K'.

HOW TO RUN
    python ks2_certify.py            (Python 3.8+, mpmath; about 2 minutes; run from this folder,
                                      since it imports ks2_model.py)
    output: printed; the saved copy is ks2_certify_output.txt.

THE MODEL (full code in ks2_model.py)
  * Periods t = 0, 1.  Aggregate state z in {g, b}; z0 = g is known; P(z1 = g) = 7/8.
  * Cobb-Douglas firm: gross return on capital 1 - delta + alpha A_z (K/L_z)^(alpha-1),
    wage W = (1-alpha) A_z (K/L_z)^alpha, labour L_z = pi (1 - u_z).
  * Labour income (den Haan et al. 2010 / Proehl 2018 form): employed W pi (1 - tau_z), unemployed W nu,
    with the wage tax tau_z = nu u_z / (pi (1 - u_z)) that finances the benefit.
  * Agent with capital k and employment e0 has cash m = (1 - delta + R0) k + y0 at t = 0 and chooses k' >= 0 to
    maximise log(m - k') + beta E log(R1~ k' + y1).  At t = 1 everything is consumed.
    Employment at t = 1 is drawn i.i.d. across agents given z1 (unemployment rate u_z1), independent of e0.
  * Equilibrium: K' = sum_i w_i k'_i(K'), where prices at t = 1 depend on K'.  One unknown number.
  * Parameters (ks2_model.PAR; chosen by us, KS-like, quarterly; not any paper's calibration):
    beta 0.99, alpha 0.36, delta 0.025, A(g) 1.01, A(b) 0.99, u(g) 0.04, u(b) 0.10, pi 10/9, nu 0.15.

THE THREE DISTRIBUTIONS (K = 40, z0 = g, so 96% employed and 4% unemployed in each)
  A: everyone holds 40.
  B: within each employment type, 30% hold 0 and 70% hold 400/7.
  C: within each employment type, half hold 20 and half hold 60.
  All three have aggregate capital 40 and mean capital 40 within each employment type (asserted exactly).

WHAT IS CERTIFIED (mpmath interval arithmetic at 60 digits plus exact rationals; no floating point decides anything)
  1. For each distribution, a rational interval (Klo, Khi) with F(Klo) > 0 and F(Khi) < 0 certified, where
     F(K') = sum_i w_i k'_i(K') - K' is excess saving.  F is continuous and strictly decreasing (notes.md,
     "uniqueness argument"), so the equilibrium exists, is unique, and lies in (Klo, Khi).
  2. The gaps: K'(B) - K'(A) and K'(C) - K'(A) are bounded below by explicit rationals (the brackets are disjoint).
  3. Constraint status at the equilibrium: which agents are certified at the borrowing limit (k' = 0) and which
     certified to save a positive amount.  Since each k'_i is non-increasing in K' and K* lies in (Klo, Khi),
     k' = 0 at Klo (Euler residual at 0 certified positive) gives k' = 0 at K*, and k' > 0 at Khi (residual at 0
     certified negative) gives k' > 0 at K*.  Reported for information; the gaps in 2 do not depend on it.

HOW EACH AGENT'S SAVING IS ENCLOSED
  For a rational K', the Euler residual G(k) = 1/(m - k) - beta E[R1~/(R1~ k + y1)] is strictly increasing in k on
  [0, m).  If G(0) > 0 is certain, k' = 0 exactly.  Otherwise bisection with certified signs gives rational
  lo <= k' <= hi.  If a sign is ever uncertain the bisection just stops with a wider (still valid) bracket.
"""
import sys, time, math
from fractions import Fraction as Fr
from ks2_model import PAR, IvBackend, cash, euler_residual

ar = IvBackend(dps=60)


def to_fr(x):
    """exact Fraction of the lower endpoint of an mpmath interval."""
    from mpmath.libmp import to_rational
    p, q = to_rational(x._mpi_[0])
    return Fr(int(p), int(q))


def kbracket(m_iv, Kp, P=PAR, steps=70):
    """rational enclosure [lo, hi] of the saving of an agent with cash m (interval) at rational K'.
    Returns (lo, hi, status): status 'zero' (certified k' = 0), 'pos' (certified k' > 0) or 'unknown'."""
    Kp_iv = ar.c(Kp)
    if ar.pos(euler_residual(ar, P, m_iv, ar.c(0), Kp_iv)):
        return Fr(0), Fr(0), 'zero'
    lo = Fr(0)
    hi = Fr(math.floor(to_fr(m_iv) * 10 ** 12) - 1, 10 ** 12)   # simple rational just below m
    assert ar.pos(euler_residual(ar, P, m_iv, ar.c(hi), Kp_iv)), "upper end not certified"
    status = 'pos' if ar.neg(euler_residual(ar, P, m_iv, ar.c(lo), Kp_iv)) else 'unknown'
    for _ in range(steps):
        mid = (lo + hi) / 2
        g = euler_residual(ar, P, m_iv, ar.c(mid), Kp_iv)
        if ar.neg(g):
            lo = mid
        elif ar.pos(g):
            hi = mid
        else:
            break
    return lo, hi, status


def F_enclosure(atoms_m, Kp, P=PAR, ksteps=70):
    br = [(w, kbracket(m, Kp, P, ksteps)) for w, m in atoms_m]
    return sum(w * b[0] for w, b in br) - Kp, sum(w * b[1] for w, b in br) - Kp


def equilibrium_bracket(atoms, K, guess_lo, guess_hi, P=PAR, steps=40, ksteps=70):
    """atoms: list of (weight, k, e0).  Returns rational (a, b) with F(a) > 0 > F(b) certified."""
    atoms_m = [(w, cash(ar, P, ar.c(k), e, ar.c(K))) for w, k, e in atoms]
    a, b = Fr(guess_lo), Fr(guess_hi)
    Fa, Fb = F_enclosure(atoms_m, a, P, ksteps), F_enclosure(atoms_m, b, P, ksteps)
    assert Fa[0] > 0 and Fb[1] < 0, ("initial bracket not certified", float(Fa[0]), float(Fb[1]))
    for _ in range(steps):
        mid = (a + b) / 2
        f = F_enclosure(atoms_m, mid, P, ksteps)
        if f[0] > 0:
            a = mid
        elif f[1] < 0:
            b = mid
        else:
            break
    return a, b


def dist(K, spec, P=PAR):
    """spec: list of (fraction, multiple of K) used within EACH employment type; shares of types from z0."""
    u0 = P['u'][P['z0']]
    return [(sh * f, mult * K, e) for e, sh in ((1, 1 - u0), (0, u0)) for f, mult in spec]


CASES = [("A: everyone holds K", [(Fr(1), Fr(1))]),
         ("B: 30% hold 0, 70% hold K/0.7", [(Fr(3, 10), Fr(0)), (Fr(7, 10), Fr(10, 7))]),
         ("C: half 0.5K, half 1.5K", [(Fr(1, 2), Fr(1, 2)), (Fr(1, 2), Fr(3, 2))])]


def certify_cases(K, P=PAR, guess=(Fr(15), Fr(25)), steps=40, ksteps=70, show=True):
    res, status = {}, {}
    for name, spec in CASES:
        t0 = time.time()
        atoms = dist(K, spec, P)
        assert sum(w * k for w, k, e in atoms) == K and sum(w for w, k, e in atoms) == 1
        for e in (0, 1):   # same mean capital within each employment type
            we = sum(w for w, k, ee in atoms if ee == e)
            assert sum(w * k for w, k, ee in atoms if ee == e) == K * we
        a, b = equilibrium_bracket(atoms, K, guess[0], guess[1], P, steps, ksteps)
        res[name] = (a, b)
        # constraint status AT THE EQUILIBRIUM K* in (a, b): k'(.) is non-increasing in K', so
        # k' = 0 at K' = a implies k' = 0 at K*;  k' > 0 certified at K' = b implies k' > 0 at K*.
        st = []
        for w, k, e in atoms:
            m = cash(ar, P, ar.c(k), e, ar.c(K))
            lo_a = kbracket(m, a, P, 30); lo_b = kbracket(m, b, P, 30)
            s_ = 'zero' if lo_a[2] == 'zero' else ('pos' if lo_b[2] == 'pos' else 'unknown')
            st.append((e, k, (lo_b[0], lo_a[1], s_)))
        status[name] = st
        if show:
            print(f"{name:34s} K' in [{float(a):.12f}, {float(b):.12f}]  width {float(b-a):.1e}  ({time.time()-t0:.0f}s)")
            sys.stdout.flush()
    gaps = {}
    A = res[CASES[0][0]]
    for n, _ in CASES[1:]:
        B = res[n]
        gaps[n] = (B[0] - A[1]) if B[0] > A[1] else (-(A[0] - B[1]) if A[0] > B[1] else None)
    return res, gaps, status


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    P = PAR
    print("Two-period KS economy, parameters:", {k: (str(v) if not isinstance(v, dict) else {a: str(b) for a, b in v.items()}) for k, v in P.items()})
    res, gaps, status = certify_cases(Fr(40), P)
    for n, gap in gaps.items():
        if gap is None:
            print(f"not separated: {n}")
        elif gap > 0:
            print(f"CERTIFIED: K'({n}) - K'(A) >= {gap} = {float(gap):.6e}")
        else:
            print(f"CERTIFIED: K'(A) - K'({n}) >= {-gap} = {float(-gap):.6e}")
    print("Constraint status at the equilibrium (k' enclosure from the bracket ends; 'zero' = certified at the"
          " limit, 'pos' = certified positive saving):")
    for n, rows in status.items():
        for e, k, (lo, hi, st) in rows:
            print(f"  {n[:2]} e0={e} k={float(k):9.4f}  k' in [{float(lo):.10f}, {float(hi):.10f}]  {st}")

"""Two-period Krusell-Smith economy with a continuum of agents (target 2).

Periods t = 0, 1.  At t = 0 the aggregate state z0 is known, agents differ in capital k and employment e0.
At t = 1 the aggregate state z1 in {g, b} and employment e1 (i.i.d. across agents given z1) are drawn,
and agents consume everything: c1 = (1 - delta + R1) k' + y1.
Cobb-Douglas firm; labour income with an unemployment benefit financed by a wage tax (Proehl 2018 /
den Haan et al. 2010 form): y = W (e pi (1 - tau_z) + (1 - e) nu), tau_z = nu u_z / (pi (1 - u_z)),
aggregate labour L_z = pi (1 - u_z), so aggregate labour income = W L.
Log utility: max log(m - k') + beta E log((1 - delta + R1(K')) k' + y1(K')),  k' >= 0.
Equilibrium: K' = sum_i w_i k'_i(K')  (a scalar fixed point; unique, see notes.md).

Parameter values are KS-like values chosen by us (quarterly); they are not claimed to be any paper's
calibration.  The same code runs in floating point (exploration) or in mpmath interval arithmetic
(certification) through the `ar` backend argument.
"""
from fractions import Fraction as Fr

PAR = dict(beta=Fr(99, 100), alpha=Fr(36, 100), delta=Fr(25, 1000),
           A={'g': Fr(101, 100), 'b': Fr(99, 100)}, u={'g': Fr(4, 100), 'b': Fr(10, 100)},
           pi=Fr(10, 9), nu=Fr(15, 100), z0='g', pgg=Fr(7, 8))


class FloatBackend:
    def c(self, q):                       # constant (Fraction) -> number
        return float(q)
    def pw(self, x, a):
        return x ** a
    def neg(self, x):  return x < 0
    def pos(self, x):  return x > 0


class IvBackend:
    def __init__(self, dps=50):
        from mpmath import iv
        iv.dps = dps
        self.iv = iv
    def c(self, q):
        q = Fr(q)
        return self.iv.mpf(q.numerator) / self.iv.mpf(q.denominator)
    def pw(self, x, a):
        return self.iv.exp(a * self.iv.log(x))
    def neg(self, x):  return x.b < 0     # certainly negative
    def pos(self, x):  return x.a > 0     # certainly positive


def prices(ar, P, z, K):
    al = ar.c(P['alpha']); L = ar.c(P['pi'] * (1 - P['u'][z])); A = ar.c(P['A'][z])
    kl = K / L
    R = al * A * ar.pw(kl, al - 1)
    W = (1 - al) * A * ar.pw(kl, al)
    return R, W


def labour_share(P, z, e):
    u = P['u'][z]; tau = P['nu'] * u / (P['pi'] * (1 - u))
    return P['pi'] * (1 - tau) if e == 1 else P['nu']


def cash(ar, P, k, e0, K):
    R0, W0 = prices(ar, P, P['z0'], K)
    return (1 - ar.c(P['delta']) + R0) * k + W0 * ar.c(labour_share(P, P['z0'], e0))


def next_states(P):
    """list of (prob, z1, e1) for t = 1 (employment i.i.d. given z1)."""
    out = []
    for z1, pz in (('g', P['pgg']), ('b', 1 - P['pgg'])):
        u = P['u'][z1]
        out += [(pz * (1 - u), z1, 1), (pz * u, z1, 0)]
    return out


def euler_residual(ar, P, m, kp, Kp):
    """G(k') = 1/(m-k') - beta E[Rt/(Rt k' + y1)]; strictly increasing in k' on [0, m)."""
    s = 0
    for p, z1, e1 in next_states(P):
        R1, W1 = prices(ar, P, z1, Kp)
        Rt = 1 - ar.c(P['delta']) + R1
        y1 = W1 * ar.c(labour_share(P, z1, e1))
        s = s + ar.c(p) * Rt / (Rt * kp + y1)
    return 1 / (m - kp) - ar.c(P['beta']) * s

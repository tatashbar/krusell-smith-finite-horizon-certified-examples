# Counterexample search for the sign theorem in the three-period economy (T = 2), with certified brackets.
# At fixed prices X (rational point near the equilibrium of A, nu = 15/100), the t = 0 saving k1(m0) is enclosed
# on a grid of cash values; second differences and slopes are then bounded rigorously.
# A certified NEGATIVE second difference or a slope outside [0, 1) would contradict the theorem.
import sys
from fractions import Fraction as F
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ks3_second_reading as K

M = K.Model(F(15, 100))
X = (F(272385, 10000), F(141020, 10000), F(140392, 10000))
h = F(1, 4)
grid = [h * j for j in range(1, 481)]                 # m0 = 0.25 ... 120
br = []
for m in grid:
    L, U = K.k1_bracket_at(M, (K.dn(m), K.up(m)), X)
    br.append((L, U))
first_pos = next(g for g, b in zip(grid, br) if b[0] > 0)
last_zero = max([g for g, b in zip(grid, br) if b[1] == 0], default=None)
print("k1 = 0 certified up to m0 =", last_zero, "; k1 > 0 certified from m0 =", first_pos)
worst2 = None; neg = 0
for j in range(1, len(grid) - 1):
    lo2 = br[j - 1][0] + br[j + 1][0] - 2 * br[j][1]  # lower bound of the second difference
    hi2 = br[j - 1][1] + br[j + 1][1] - 2 * br[j][0]  # upper bound
    if hi2 < 0: neg += 1
    worst2 = hi2 if worst2 is None else min(worst2, hi2)
print("grid points with a certified negative second difference:", neg)
print("smallest upper bound of a second difference: %.3e (>= 0 means none can be certified negative)" % (worst2 / K.SC))
smin = min((br[j + 1][0] - br[j][1]) for j in range(len(grid) - 1)) / K.SC / float(h)
smax = max((br[j + 1][1] - br[j][0]) for j in range(len(grid) - 1)) / K.SC / float(h)
print("slopes over grid steps lie in [%.6f, %.6f]" % (smin, smax))
assert neg == 0 and smin > -1e-15 and smax < 1
# strict convexity where saving is positive: the lower bounds of the second differences
pos = [(br[j - 1][0] + br[j + 1][0] - 2 * br[j][1]) / K.SC for j in range(1, len(grid) - 1) if br[j - 1][0] > 0]
print("second differences where k1 > 0: lower bounds between %.3e and %.3e" % (min(pos), max(pos)))
print("CHECK PASSED: no violation of convexity or of the slope bounds on the grid")

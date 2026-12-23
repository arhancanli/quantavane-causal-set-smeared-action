"""Checks of the definition of the smeared action (Section 2 of the paper). Exact fractions, except part 3.
Usage: python3 check_action.py            all checks
       python3 check_action.py --wrong    the same with a shifted index in f; this run must end without the line RESULT ALL CHECKS PASSED"""
import cmath, math, random, sys
from fractions import Fraction as F
from smeared_action import C, MASS, f, closure, interval_sizes, natural_orders, popcount

wrong = "--wrong" in sys.argv
g = (lambda d, m, e: f(d, m + 1, e)) if wrong else f            # shift = the ends of the interval are not counted correctly
bad = 0

# 1. The formulas printed in the literature for d = 2 and d = 4.
for e in (F(1, 3), F(2, 7), F(9, 10)):
    q = 1 - e
    for m in range(40):
        p2 = q**m * (1 - 2*e*m/q + e**2*m*(m-1)/(2*q**2))
        p4 = q**m * (1 - 9*e*m/q + 8*e**2*m*(m-1)/q**2 - F(4, 3)*e**3*m*(m-1)*(m-2)/q**3)
        bad += p2 != g(2, m, e)
        bad += p4 != g(4, m, e)
print("1. printed formulas for f_2 and f_4, m < 40, three values of eps: %d differences" % bad)


def thinning(rel, n, d, e):
    """Mean of (number of elements) - sum_j C_{j+1} N_j over the random subsets that keep each element with probability eps."""
    mean = F(0)
    down = [sum(1 << i for i in range(n) if rel[i] >> j & 1) for j in range(n)]
    for keep in range(1 << n):
        s = popcount(keep)
        w = e**s * (1 - e)**(n - s)
        for x in range(n):
            if keep >> x & 1:
                for y in range(n):
                    if keep >> y & 1 and rel[x] >> y & 1:
                        k = popcount(rel[x] & down[y] & keep)
                        if k < len(C[d]):
                            s -= C[d][k]
        mean += s * w
    return mean


# 2. The smeared action is the mean of the action of a random subset.
rnd = random.Random(1)
cases = [(r, n) for n in (1, 2, 3, 4) for r in natural_orders(n)]
for _ in range(2):
    n = 7
    cases.append((closure([sum(1 << j for j in range(i + 1, n) if rnd.random() < .35) for i in range(n)], n), n))
miss = 0
for rel, n in cases:
    e = F(2, 5)
    sizes = interval_sizes(rel, n)
    for d in (2, 4):
        miss += thinning(rel, n, d, e) != e * (n - e * sum(g(d, m, e) for m in sizes))
print("2. eps (n - eps sum f) = mean over random subsets: %d orders, %d differences" % (len(cases), miss))
bad += miss

# 3. Lemma 8: f_d(m, eps) = int w^m dnu(w) with |w| <= 1 - eps/2 and total mass at most M_d (floating point).
worst = 0
for d in (2, 4):
    for e in (.05, .3, 1.):
        M = 128
        ws = [1 - e + e/2 * cmath.exp(2j*math.pi*l/M) for l in range(M)]
        nu = [sum(c * 2**j * cmath.exp(-2j*math.pi*l*j/M) for j, c in enumerate(C[d])) / M for l in range(M)]
        worst = max([worst] + [abs(sum(a * w**m for a, w in zip(nu, ws)) - g(d, m, e)) for m in range(100)])
        bad += max(map(abs, ws)) > 1 - e/2 + 1e-12 or sum(map(abs, nu)) > MASS[d]
        bad += any(abs(f(d, m, e)) > MASS[d] * (1 - e/2)**m * (1 + 1e-9) for m in range(300))
print("3. representation by powers, d = 2, 4: largest error %.1e; masses at most %d and %d" % (worst, MASS[2], MASS[4]))
bad += worst > 1e-9
if bad:
    print("FAILED: %d" % bad)
    sys.exit(1)
print("RESULT ALL CHECKS PASSED")

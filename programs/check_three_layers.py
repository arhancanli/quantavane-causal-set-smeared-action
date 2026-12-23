"""Checks of the statements on the three-layer sum (Section 8 of the paper)."""
import cmath, itertools, math, random, sys
from math import comb
from smeared_action import MASS, f

rnd = random.Random(3)
bad = 0

# 1. The bound |C(Gamma, w)| <= (3 + r)^mu (2 theta)^(h - 2 mu) for one element of the middle layer. Control: r replaced by r/2 in the bound.
worst, over, cases = 0., 0, 0
while cases < 3000:
    a, c = rnd.randint(1, 3), rnd.randint(1, 3)
    r = .9 * rnd.random()
    theta = min(1, (1 + r)/2 + rnd.random() * (1 - r)/2)
    z = cmath.exp(2j * math.acos(theta))
    G = {(u, v): r * (1 if rnd.random() < .5 else rnd.random()) * (1 if rnd.random() < .5 else cmath.exp(2j*math.pi*rnd.random()))
         for u in range(a) for v in range(c) if rnd.random() < .5}
    if not G:
        continue
    used, mu = set(), 0
    for u, v in G:                                  # the first maximal matching
        if (0, u) not in used and (1, v) not in used:
            used |= {(0, u), (1, v)}; mu += 1
    total = 0
    for s in itertools.product((0, 1), repeat=a):
        for t in itertools.product((0, 1), repeat=c):
            w = z**(sum(s) + sum(t))
            for (u, v), g in G.items():
                if s[u] and t[v]:
                    w *= g
            total += w
    q = abs(total) / ((3 + r)**mu * (2*theta)**(a + c - 2*mu))
    worst = max(worst, q)
    over += abs(total) > (3 + r/2)**mu * (2*theta)**(a + c - 2*mu)
    cases += 1
print("1. bound for one column: %d random cases, largest ratio %.4f; control with a smaller bound: %d counterexamples" % (cases, worst, over))
bad += worst > 1 + 1e-9 or over == 0


def layer_sum(phi, b, m, c):
    """sum over R of exp(i b S(P_R)) for |A_1| = 1, |A_2| = m, |A_3| = c, divided by (1+z)^(m(1+c)): dynamic programming over A_2,
    the state is the number of common neighbours k for each of the c pairs"""
    z = cmath.exp(1j * b * phi(0))
    steps = {}
    for t in itertools.product((0, 1), repeat=c):
        steps[(0,) * c] = steps.get((0,) * c, 0) + z**sum(t)
        steps[t] = steps.get(t, 0) + z**(1 + sum(t))
    norm = (1 + z)**(1 + c)
    state = {(0,) * c: 1}
    for _ in range(m):
        new = {}
        for k, x in state.items():
            for t, y in steps.items():
                key = tuple(map(sum, zip(k, t)))
                new[key] = new.get(key, 0) + x * y / norm
        state = new
    return sum(x * cmath.exp(1j * b * sum(phi(k) for k in key)) for key, x in state.items())


# 2. Proposition 13 for |A_1| = 1, |A_3| = 1, 2: the smeared action with beta = eps/7056, and a test function with the largest mass allowed.
worst, cases = 0., 0
for e in (1., .8):
    for c in (1, 2):
        for m in (40,):
            for kind in range(2):
                if kind == 0:
                    r, phi, b = 1 - e/2, (lambda k: f(4, k, e)), e/7056
                else:
                    r, al = 1 - e/2, 6.28*rnd.random()
                    phi, b = (lambda k: r**k * math.cos(al*k)), e/48
                g, h = 1 - r, 1 + c
                X = h*h/4 * math.exp(-.187*g*m)
                if X < 1:
                    E = abs(layer_sum(phi, b, m, c) - 1)
                    worst = max(worst, E * (1 - X)/X); cases += 1
print("2. sum over all links between three given layers: %d cases, largest |E| / bound %.1e" % (cases, worst))
bad += worst > 1 or cases < 6

# 3. Lemma 12: |T_n(z)| = theta^(n^2/4) T_n(1) (1 + error), error <= 14 beta for beta <= 1; and the sum in its proof.
s = max(sum(2**(1 - j*j + abs(j)) * j*j * math.exp(j*j/7) for j in (k + o for k in range(-30, 31))) for o in (0, .5))
print("3. the sum in the proof of Lemma 12 is at most %.3f" % s)
bad += s > 14
worst = 0.
for n in (9, 20, 41, 100):
    p = [comb(n, m) * 2.**(n - m) * 2.**(m*(n - m) - n*n/4) for m in range(n + 1)]
    for beta in (.002, .01, .05, .3, 1.):
        w = -math.log(math.cos(beta/2)) - .5j*beta
        q = sum(x * cmath.exp(w * (m - n/2)**2) for m, x in enumerate(p)) / sum(p)
        worst = max(worst, abs(q - 1) / (14*beta))
        if n == 9:                                  # the same number from the definition of T_n
            T = sum(comb(n, m) * 2**(n - m) * (1 + cmath.exp(1j*beta))**(m*(n - m)) for m in range(n + 1))
            T1 = sum(comb(n, m) * 2**(n - m) * 2**(m*(n - m)) for m in range(n + 1))
            bad += abs(T/T1 - math.cos(beta/2)**(n*n/4) * cmath.exp(1j*beta*n*n/8) * q) > 1e-9
print("   largest error / (14 beta) %.4f" % worst)
bad += worst > 1
if bad:
    print("FAILED: %d" % bad)
    sys.exit(1)
print("RESULT ALL CHECKS PASSED")

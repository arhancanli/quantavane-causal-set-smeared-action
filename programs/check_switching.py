"""Checks of the switching lemma with a tail (Lemma 10 of the paper) on small orders, straight from the definitions.
For a set T' of pairs of T(P) all orders P_s are built. Tested: they are orders with the same Top, Btm and T; pairs in T' have empty
intervals; every other interval has kappa + (sum of bits) elements, with kappa >= K if there are bits; and the bound of Lemma 10.
Controls: without condition (b1), or without (b2), there must be counterexamples."""
import cmath, itertools, math, random, sys
from smeared_action import closure, is_order, natural_orders, popcount, up_sets


def switchable(up, down, n, K, s, E1, E2, drop=""):
    E0 = ((1 << n) - 1) & ~(E1 | E2)
    out = []
    for x in range(n):
        if E1 >> x & 1:
            for m in range(n):
                if E2 >> m & 1 and not up[x] & down[m] and popcount(down[m] & E0) > s and popcount(up[x] & E0) > s and not up[m] >> x & 1:
                    b1 = all(popcount(up[u] & down[m] & E0) >= K for u in range(n) if down[x] >> u & 1)
                    b2 = all(popcount(up[x] & down[v] & E0) >= K for v in range(n) if up[m] >> v & 1)
                    if (b1 or drop == "b1") and (b2 or drop == "b2"):
                        out.append((x, m))
    return out


def test(rel, n, K, s, E1, E2, rnd, drop="", bound=True, most=5):
    """Returns (dimension of the cube, number of violated statements, |sum| / bound, kinds of pairs that occur)"""
    down = up_sets(rel, n)
    top = [v for v in range(n) if popcount(rel[v]) <= s]
    btm = [v for v in range(n) if popcount(down[v]) <= s]
    T = switchable(rel, down, n, K, s, E1, E2, drop)
    if not T:
        return 0, 0, 0., ()
    Tp = T if len(T) <= most else rnd.sample(T, most)
    base = list(rel)
    for x, m in Tp:
        base[x] &= ~(1 << m)
    bdown = up_sets(base, n)
    third = {}
    kinds = set()
    for u in range(n):
        for v in range(n):
            if base[u] >> v & 1:
                bits = [i for i, (x, m) in enumerate(Tp) if (x == u and base[m] >> v & 1) or (m == v and base[u] >> x & 1)]
                kappa = popcount(base[u] & bdown[v])
                third[u, v] = (kappa, bits)
                kinds.add((any(Tp[i][0] == u for i in bits), any(Tp[i][1] == v for i in bits)))
    wrong = sum(1 for k, bits in third.values() if bits and k < K)
    # test function: phi(0) = 1, arbitrary values below K, and for k >= K a constant plus powers w^(k-K), w in [0,1] or |w| <= r
    r, eta, al, w1 = .2 + .7*rnd.random(), .3*rnd.random(), 6.28*rnd.random(), rnd.random()
    low = [1.] + [rnd.uniform(-3, 3) for _ in range(K)]
    b, c = 6.28*rnd.random(), rnd.uniform(-2, 2)
    phi = lambda k: low[k] if k < K else c + eta*r**(k-K)*math.cos(al*(k-K)) + eta*w1**(k-K)          # mass at most 2 eta
    Z = 0
    for sig in itertools.product((0, 1), repeat=len(Tp)):
        q = list(base)
        for t, (x, m) in zip(sig, Tp):
            q[x] |= t << m
        qd = up_sets(q, n)
        if not is_order(q, n):
            wrong += 1
            continue
        wrong += [v for v in range(n) if popcount(q[v]) <= s] != top or [v for v in range(n) if popcount(qd[v]) <= s] != btm
        wrong += switchable(q, qd, n, K, s, E1, E2, drop) != T
        S = 0
        for u in range(n):
            for v in range(n):
                if q[u] >> v & 1:
                    k = popcount(q[u] & qd[v])
                    if (u, v) in Tp:
                        wrong += k != 0
                    else:
                        wrong += (u, v) not in third or k != third[u, v][0] + sum(sig[i] for i in third[u, v][1])
                    S += phi(k)
        Z += cmath.exp(1j*b*S)
    theta = max(abs(math.cos(b/2)), (1 + r)/2)
    pairs = sum(1 for k, bits in third.values() if bits)
    return len(Tp), wrong, abs(Z) / ((2*theta)**len(Tp) * math.exp(b*2*eta*pairs)), tuple(kinds)


rnd = random.Random(7)
bad = 0
# 1. All naturally labelled orders with 5 elements, s = 0, K = 1, all choices of E1 below and E2 in Top.
cubes, worst = 0, 0.
n = 5
for rel in natural_orders(n):
    top = [v for v in range(n) if rel[v] == 0]
    rest = [v for v in range(n) if rel[v]]
    for a in range(1, 1 << len(rest)):
        for c in range(1, 1 << len(top)):
            E1 = sum(1 << rest[i] for i in range(len(rest)) if a >> i & 1)
            E2 = sum(1 << top[i] for i in range(len(top)) if c >> i & 1)
            t, w, ratio, _ = test(rel, n, 1, 0, E1, E2, rnd)
            if t:
                cubes += 1; bad += w; worst = max(worst, ratio)
print("1. all natural orders with 5 elements, all splits: %d cubes, %d violated statements, largest |sum|/bound %.4f" % (cubes, bad, worst))
bad += worst > 1 + 1e-9


def layered(rnd):
    sizes = (2, rnd.randint(4, 6), rnd.randint(4, 5), 2)
    n, start = sum(sizes), 0
    layer = [i for i, h in enumerate(sizes) for _ in range(h)]
    rel = [sum(1 << j for j in range(n) if layer[j] == layer[i] + 1 and rnd.random() < (.5 if layer[i] == 1 else .75)) for i in range(n)]
    E1 = sum(1 << i for i in range(n) if layer[i] == 1 and rnd.random() < .5)
    E2 = sum(1 << i for i in range(n) if layer[i] == 2 and rnd.random() < .5)
    if rnd.random() < .5:                           # u < y1, e1, e2 inside the second layer, y2 < v inside the third one, e1, e2 < v
        u, y1, e1, e2 = sorted(rnd.sample([i for i in range(n) if layer[i] == 1], 4))
        y2, v = sorted(rnd.sample([i for i in range(n) if layer[i] == 2], 2))
        rel[u] |= 1 << y1 | 1 << e1 | 1 << e2
        for i in (y1, e1, e2):
            rel[i] &= ~(1 << y2)
        rel[e1] |= 1 << v
        rel[e2] |= 1 << v
        rel[y2], rel[v] = 1 << v, 0
        E1 = (E1 | 1 << u | 1 << y1) & ~(1 << e1 | 1 << e2)
        E2 |= 1 << y2 | 1 << v
    return closure(rel, n), n, E1, E2


# 2. Random orders with four layers and 12 to 15 elements, s = 1 (some with s = 2), K = 1, 2; 3. the controls.
for drop in ("", "b1", "b2"):
    cubes, wrong, worst, seen = 0, 0, 0., set()
    for trial in range(2500 if not drop else 400):
        rel, n, E1, E2 = layered(rnd)
        s, K = rnd.choice((1, 1, 2)), rnd.choice((1, 2))
        top = sum(1 << v for v in range(n) if popcount(rel[v]) <= s)
        E1 &= ~top; E2 &= top
        t, w, ratio, kinds = test(rel, n, K, s, E1, E2, rnd, drop, most=4)
        if t:
            cubes += 1; wrong += w; worst = max(worst, ratio); seen |= set(kinds)
    if not drop:
        print("2. random orders with four layers: %d cubes, %d violated statements, largest |sum|/bound %.4f" % (cubes, wrong, worst))
        print("   kinds of intervals that occur (bits below, bits above): %s" % sorted(seen))
        bad += wrong + (worst > 1 + 1e-9) + (len(seen) != 4)
    else:
        print("3. control, condition (%s) left out: %d cubes, %d violated statements (must be positive)" % (drop, cubes, wrong))
        bad += wrong == 0
if bad:
    print("FAILED: %d" % bad)
    sys.exit(1)
print("RESULT ALL CHECKS PASSED")

"""Path sums over all partial orders with n <= 6 elements, computed from the definition of the smeared action in d = 4.
Method A lists the naturally labelled orders N and uses, for a function F that does not depend on the labels,
   sum over labelled orders of F = sum over N of n! F(N) / e(N),     sum over isomorphism classes of F = sum over N of |Aut N| F(N) / e(N),
where e(N) is the number of linear extensions. Method B (n <= 5) lists all labelled orders and finds the classes by canonical forms.
Tested: the known numbers of orders, the agreement of A and B, the values at beta = 0, the period 2 pi at eps = 1.
These sizes say nothing about the theorems of the paper, which are about very large n."""
import cmath, itertools, math, sys
from fractions import Fraction as F
from functools import lru_cache
from smeared_action import f, interval_sizes, natural_orders, popcount, up_sets

KNOWN = {"labelled": [1, 3, 19, 219, 4231, 130023], "natural": [1, 2, 7, 40, 357, 4824], "classes": [1, 2, 5, 16, 63, 318]}
bad = 0


def linear_extensions(rel, n):
    down = up_sets(rel, n)

    @lru_cache(None)
    def count(done):
        if done == (1 << n) - 1:
            return 1
        return sum(count(done | 1 << v) for v in range(n) if not done >> v & 1 and not down[v] & ~done)
    return count(0)


def automorphisms(rel, n):
    down = up_sets(rel, n)
    kind = [(popcount(rel[v]), popcount(down[v])) for v in range(n)]

    def extend(img):
        i = len(img)
        if i == n:
            return 1
        return sum(extend(img + [v]) for v in range(n) if v not in img and kind[v] == kind[i]
                   and all((rel[j] >> i & 1) == (rel[img[j]] >> v & 1) and (rel[i] >> j & 1) == (rel[v] >> img[j] & 1) for j in range(i)))
    return extend([])


def labelled(n):
    """all labelled orders: a new element n-1 gets a down-set below it and an up-set above it, every element of the first below every one of the second"""
    if n == 1:
        return [[0]]
    out = []
    m = n - 1
    for rel in labelled(m):
        down = up_sets(rel, m)
        ups = [U for U in range(1 << m) if all(not U >> v & 1 or not rel[v] & ~U for v in range(m))]
        for D in range(1 << m):
            if all(not D >> v & 1 or not down[v] & ~D for v in range(m)):
                for U in ups:
                    if all(not D >> v & 1 or not U & ~rel[v] for v in range(m)):
                        out.append([rel[v] | ((D >> v & 1) << m) for v in range(m)] + [U])
    return out


def canonical(rel, n):
    return min(tuple(sorted((p[i], p[j]) for i in range(n) for j in range(n) if rel[i] >> j & 1)) for p in itertools.permutations(range(n)))


def table(items):
    """items: (interval sizes, weight). Collects equal multisets of interval sizes."""
    t = {}
    for sizes, w in items:
        key = tuple(sorted(sizes))
        t[key] = t.get(key, 0) + w
    return t


def ratio(t, e, beta):
    """|sum of exp(i S)| / number, S = -beta sum f_4(m, eps); the term with n only is a constant phase"""
    return abs(sum(w * cmath.exp(-1j * beta * sum(f(4, m, e) for m in key)) for key, w in t.items())) / sum(t.values())


A = {}
for n in range(1, 7):
    rows = [(interval_sizes(N, n), linear_extensions(N, n), automorphisms(N, n)) for N in natural_orders(n)]
    A["natural", n] = table((s, 1) for s, x, a in rows)
    A["labelled", n] = table((s, F(math.factorial(n), x)) for s, x, a in rows)
    A["classes", n] = table((s, F(a, x)) for s, x, a in rows)
    for ens in KNOWN:
        bad += sum(A[ens, n].values()) != KNOWN[ens][n - 1]
print("1. numbers of orders for n = 1, ..., 6, three ensembles: %d wrong" % bad)
A = {k: {key: float(w) for key, w in t.items()} for k, t in A.items()}

miss = 0
for n in range(1, 6):
    L = labelled(n)
    B = table((interval_sizes(P, n), 1) for P in L)
    miss += set(B) != set(A["labelled", n]) or any(abs(B[k] - A["labelled", n][k]) > 1e-6 for k in B)
    if n <= 4:
        reps = {}
        for P in L:
            reps.setdefault(canonical(P, n), interval_sizes(P, n))
        B = table((s, 1) for s in reps.values())
        miss += set(B) != set(A["classes", n]) or any(abs(B[k] - A["classes", n][k]) > 1e-6 for k in B)
print("2. second method, labelled orders n <= 5, classes n <= 4: %d differences" % miss)
bad += miss

print("3. |sum| / number of orders for n = 4, 5, 6")
for e, beta, name in ((1., .5, "0.5"), (.3, .5, "0.5"), (.3, math.pi, "pi"), (.3, 2*math.pi, "2 pi")):
    print("   eps = %.1f, beta = %-4s" % (e, name), "; ".join("%s %s" % (ens, " ".join("%.4f" % ratio(A[ens, n], e, beta) for n in (4, 5, 6))) for ens in KNOWN))
for ens in KNOWN:
    for n in range(1, 7):
        bad += abs(ratio(A[ens, n], .3, 0.) - 1) > 1e-12
        bad += abs(ratio(A[ens, n], 1., .7) - ratio(A[ens, n], 1., .7 + 2*math.pi)) > 1e-9        # integer coefficients at eps = 1
control = sum(abs(ratio(A[ens, 6], .3, .7) - ratio(A[ens, 6], .3, .7 + 2*math.pi)) > 1e-3 for ens in KNOWN)
print("4. control: at eps = 0.3 the period 2 pi must be lost: it is lost for %d of 3 ensembles" % control)
bad += control != 3
if bad:
    print("FAILED: %d" % bad)
    sys.exit(1)
print("RESULT ALL CHECKS PASSED")

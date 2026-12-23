"""The smeared Benincasa-Dowker-Glaser action, from its definition. Used by the three check programs."""
from math import comb

C = {2: (1, -2, 1), 4: (1, -9, 16, -8)}             # weights of the pairs with 0, 1, 2, 3 elements strictly between them
MASS = {d: sum(abs(c) * 2**j for j, c in enumerate(C[d])) for d in C}      # M_2 = 9, M_4 = 147


def f(d, m, e):
    """f_d(m, eps): each of the m elements between the two ends is kept with probability eps; mean of the weight C."""
    return sum(c * comb(m, j) * e**j * (1 - e)**(m - j) for j, c in enumerate(C[d]) if j <= m)


def up_sets(rel, n):
    """rel[i] = bit mask of the elements above i. Returns the masks of the elements below."""
    down = [0] * n
    for i in range(n):
        for j in range(n):
            if rel[i] >> j & 1:
                down[j] |= 1 << i
    return down


def popcount(x):
    return bin(x).count("1")


def interval_sizes(rel, n):
    """The numbers of elements strictly between x and y, for all pairs x < y."""
    down = up_sets(rel, n)
    return [popcount(rel[x] & down[y]) for x in range(n) for y in range(n) if rel[x] >> y & 1]


def closure(rel, n):
    rel = list(rel)
    for k in range(n):
        for i in range(n):
            if rel[i] >> k & 1:
                rel[i] |= rel[k]
    return rel


def is_order(rel, n):
    """irreflexive and transitive"""
    for i in range(n):
        if rel[i] >> i & 1:
            return False
        for j in range(n):
            if rel[i] >> j & 1 and rel[j] & ~rel[i]:
                return False
    return True


def natural_orders(n):
    """All partial orders on 0, ..., n-1 in which x below y implies x < y as integers, as lists of masks of upper elements."""
    level = [[0]]
    for m in range(1, n):
        new = []
        for rel in level:
            for low in range(1 << m):               # the elements below the new element m: must be a down-set
                if all(not (low >> j & 1) or not (up_bit(rel, i, j) and not low >> i & 1) for j in range(m) for i in range(j)):
                    new.append([rel[i] | ((low >> i & 1) << m) for i in range(m)] + [0])
        level = new
    return level


def up_bit(rel, i, j):
    return rel[i] >> j & 1

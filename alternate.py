"""A symbolic census by alternate triples. Python 3.10+, standard library.

Fix an unordered triple of alternate vertices of a six-cycle. Call these
vertices rows. For each of the three row pairs, choose a common neighbour
(a column) outside the rows, prescribing the unordered pair of edge colours.
If the three colour pairs partition the palette, the columns must be distinct:
two coincident columns would repeat their edge to the shared row. Thus we
can multiply the three counts of columns without inclusion-exclusion.
Every unoriented simple rainbow cycle has exactly two alternate triples.

For d=2m, let the rows meet j blocks, ignoring z. Fix the j blocks first.
Each column count has the form A+B(m-j), where A counts z and columns in
the chosen blocks and B counts columns in one fresh block. The product is
computed as a polynomial, with no interpolation. Sum over the triples meeting
all j blocks, multiply by binom(m,j), sum over j=1,2,3, then divide by two.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial


def check(ok, *info):
    if not ok:
        raise ArithmeticError(info)


# Vertex = block, parity, side (A=0), label. The extra vertex z is in B.
Z = (-1, 0, 1, -1)
COLOURS = frozenset(product((0, 1), range(3)))  # (palette, index)


def block(k):
    return list(product((k,), (0, 1), (0, 1), range(3)))


def colour(x, y):
    check(x != y)
    if x == Z or y == Z:
        _, _, v, j = y if x == Z else x
        return (1-v, (1-v-j) % 3)
    h, p, u, i = x
    k, q, v, j = y
    s = (i+j) % 3
    if h == k:
        if u == v == 1:
            if p == q:  # different labels at the same index
                return (0, (s+1) % 3)
            if i == j:  # exceptional matching inside B
                return (1, (s-1) % 3)
        if u != v and p == q and (j-i) % 3 == (v-u) % 3:
            return (0, (s-1) % 3)  # exceptional matching across the cut
    return (u ^ v, s)


def graph(m):
    vertices = [Z] + [v for k in range(m) for v in block(k)]
    for x in vertices:
        counts = Counter(colour(x, y) for y in vertices if x != y)
        check(counts.keys() == COLOURS and set(counts.values()) == {2*m})
    for x, y in combinations(vertices, 2):
        check(colour(x, y) == colour(y, x))
    return vertices


# Coefficient lists start at degree zero.
def multiply(p, q):
    r = [0] * (len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i+j] += x*y
    return r


def add_to(p, q):
    for i, x in enumerate(q):
        p[i] += x


def columns(x, y, rows, chosen, fresh):
    options = {}
    for index, vertices in enumerate((chosen, fresh)):
        for w in vertices:
            if w not in rows:
                pair = frozenset((colour(x, w), colour(y, w)))
                if len(pair) == 2:
                    options.setdefault(pair, [0, 0])[index] += 1
    return options


def triples(j):
    chosen, fresh = graph(j), block(j)
    total, n = [0]*4, 0
    for rows in combinations(chosen, 3):
        if len({v[0] for v in rows if v != Z}) != j:
            continue
        n += 1
        paths = [columns(x, y, rows, chosen, fresh)
                 for x, y in combinations(rows, 2)]
        for e, a in paths[0].items():
            for f, b in paths[1].items():
                if e & f:
                    continue
                rest = COLOURS - (e | f)
                if rest in paths[2]:
                    add_to(total, multiply(multiply(a, b), paths[2][rest]))
    print(f"j={j}, triples={n}, coefficients in m-j={total}")
    return total


def polynomial():
    total, falling = [0]*7, [1]
    for j in (1, 2, 3):
        falling = multiply(falling, [1-j, 1])  # j! times binom(m,j)
        shifted, power = [0]*4, [1]
        for coefficient in triples(j):
            add_to(shifted, [t*coefficient for t in power])
            power = multiply(power, [-j, 1])
        add_to(total, [Fraction(x, 2*factorial(j))
                       for x in multiply(falling, shifted)])
    result = [v/2**k for k, v in enumerate(total)]  # m=d/2
    print("Coefficients in d, degrees 0 to 6:", *result)
    check(result == [0, 66, -189, 222, -282, 162, 0])


def small_control():
    # One direct test of every simple six-cycle in K13, without colour pruning.
    vertices = graph(1)
    total = rainbow = 0
    for x, *others in combinations(vertices, 6):
        for perm in permutations(others):
            if perm[0] < perm[-1]:
                total += 1
                cycle = (x, *perm, x)
                rainbow += len(set(map(colour, cycle, cycle[1:]))) == 6
    print("K13, all and rainbow six-cycles:", total, rainbow)
    check((total, rainbow) == (102960, 1824))


if __name__ == "__main__":
    polynomial()
    small_control()

"""Exhaustive d=2 audit of the spectral bound for M. Python 3.10+, no packages.

Every first colour is a disjoint union of even cycles in a 6 by 6
bipartite graph. Permuting rows and columns independently gives one of four
partitions of 6 by the half-lengths of the cycles. In each cycle, take the
identity and one cyclic shift as its two perfect matchings. For these four
templates every choice of the second colour is listed. The third is forced.

The counts use ordered walks, with collisions allowed. The endpoint sets
are unrestricted apart from their sizes (0,1,2). The tables include
symmetric examples with the two sets of indices identified, allowing loops.
The checks concern exactly regular tables. The estimates for missing edges
and removal of repeated vertices require the argument in the paper.
"""
from itertools import combinations, product
from math import factorial


def require(test, *msg):
    if not test:
        raise ArithmeticError(msg)


d = 2
n = 3*d
V = range(n)
SETS = [S for k in range(d+1) for S in combinations(V, k)]


def tables(parts):
    """Enumerate all extensions of a fixed first colour, one row at a time."""
    shifted = []
    for k in parts:
        a = len(shifted)
        shifted.extend(a + ((i+1) % k) for i in range(k))
    available = [set(V) - {i, shifted[i]} for i in V]
    capacity = [2]*n
    table = []

    def generate(i):
        if i == n:
            require(not any(capacity))
            yield tuple(table)
            return
        for j, k in combinations(sorted(available[i]), 2):
            if capacity[j] and capacity[k]:
                capacity[j] -= 1
                capacity[k] -= 1
                row = tuple(0 if col not in available[i]
                            else 1 if col in (j, k) else 2 for col in V)
                table.append(row)
                yield from generate(i+1)
                table.pop()
                capacity[j] += 1
                capacity[k] += 1

    return generate(0)


def audit(T):
    """Count walks directly and test the centred lower bound for M."""
    for row in (*T, *zip(*T)):
        require(all(row.count(i) == d for i in range(3)))
    mono = {}
    for u, v in product(V, repeat=2):
        one = three = 0
        for q, p in product(V, repeat=2):
            colours = {T[u][q], T[p][q], T[p][v]}
            one += len(colours) == 1
            three += len(colours) == 3
        require(three == 2*one)
        mono[u, v] = one
    strict = 0
    for U, W in product(SETS, repeat=2):
        k, l = len(U), len(W)
        M = sum(mono[u, v] for u in U for v in W)
        # M >= d^2 k l - (3/4) d^3 sqrt(k (1-k/n) l (1-l/n)).
        lhs = 16*n*n*max(0, d*d*k*l-M)**2
        rhs = 9*d**6*k*(n-k)*l*(n-l)
        require(lhs <= rhs, U, W, M, T)
        strict += lhs < rhs
    return strict


def symbolic():
    # Polynomial identity for the spectral bound, degree at most six.
    for x in range(7):
        require(1-(4*x**3-3*x)**2 == (1-x*x)*(4*x*x-1)**2)
    # F''(x) = 9/(4(2x(3-x))^(3/2)), by clearing the denominator.
    for x in range(3):
        require(4*x*(3-x)+(3-2*x)**2 == 9)
    # 9-3 sqrt(10)/2 > 4.25658 and < 4.25659.
    require((2*(900000-425658))**2 > 90*100000**2 >
            (2*(900000-425659))**2)


if __name__ == "__main__":
    symbolic()
    total = strict = labeled = 0
    for shape in ((6,), (4, 2), (3, 3), (2, 2, 2)):
        count = 0
        for T in tables(shape):
            strict += audit(T)
            count += 1
        total += count
        # A cycle of length 2k has 2k automorphisms preserving the two
        # sides. Equal-length cycles may also be permuted arbitrarily.
        stabilizer = 1
        for k in set(shape):
            r = shape.count(k)
            stabilizer *= (2*k)**r * factorial(r)
        orbit, remainder = divmod(factorial(n)**2, stabilizer)
        require(remainder == 0)
        labeled += count * orbit
        print(shape, "labelled first colours", orbit, "extensions", count)
    require((total, labeled) == (2118, 35599500))
    require((total*len(SETS)**2, strict) == (1025112, 934038))
    print("Matrices tested", total, "labelled covered", labeled)
    print("Endpoint pairs", total * len(SETS)**2, "strict", strict)
    print("Integer inequalities verified.")

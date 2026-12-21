"""An independent count of the cycles in upper.tex. Python 3.10+, no packages.

Build six edge sets by editing a template. Join pairs of length-three paths
with complementary colours, excluding shared interior vertices by counting
their incidences. No orbit or ordering reductions are used.
"""
from collections import defaultdict
from itertools import combinations
from math import comb


def require(condition):
    if not condition:
        raise ValueError("check failed")


def construction(d):
    require(d >= 2 and d % 2 == 0)
    A = [[(0, i, r) for r in range(d)] for i in range(3)]
    B = [[(1, i, r) for r in range(d)] for i in range(3)]
    z = (2, 0, 0)
    vertices = [v for group in A + B for v in group] + [z]
    edge = {}

    def put(v, w, palette, index):
        edge[frozenset((v, w))] = 3 * palette + index % 3

    for v, w in combinations(vertices[:-1], 2):
        put(v, w, v[0] != w[0], v[1] + w[1])
    for i in range(3):
        j = (i + 1) % 3
        for r in range(d):
            put(A[i][r], B[j][r], 0, 2*i)
            put(B[i][r], B[j][r], 0, 2*i+2)
            put(z, A[i][r], 1, 2*i+1)
            put(z, B[i][r], 0, 2*i)
        for r in range(0, d, 2):
            put(B[i][r], B[i][r+1], 1, 2*i-1)
    require(len(edge) == comb(6*d+1, 2))
    table = [[0 if v == w else 1 << edge[frozenset((v, w))]
              for w in vertices] for v in vertices]
    for row in table:
        require(all(row.count(1 << c) == d for c in range(6)))
    return table


def census(d):
    table = construction(d)
    n = len(table)
    total = 0
    for x, row in enumerate(table):
        front, back = defaultdict(list), defaultdict(list)
        for u, first in enumerate(row):
            if not first:
                continue
            for v, second in enumerate(table[u]):
                if not second or second & first or v == x:
                    continue
                two = first | second
                pair = min(u, v)*n + max(u, v)
                for y, third in enumerate(table[v]):
                    if y <= x or y == u or not third or third & two:
                        continue
                    mask = third | two
                    if mask & 1:
                        front[y, mask].append(pair)
                    else:
                        back[y, mask ^ 63].append(pair)
        # For complementary colour sets the vertex pairs are unordered.
        # Subtract both ways to meet once, then add back double meetings.
        for key, paths in front.items():
            others = back.get(key)
            if not others:
                continue
            freq, degree = defaultdict(int), [0]*n
            for code in paths:
                u, v = divmod(code, n)
                freq[code] += 1
                degree[u] += 1
                degree[v] += 1
            for code in others:
                u, v = divmod(code, n)
                total += len(paths) - degree[u] - degree[v] + freq.get(code, 0)
    # Three choices of an unordered opposite pair, with x<y.
    require(total % 3 == 0)
    return total // 3


def main():
    differences = [0]
    for d in range(2, 11, 2):
        observed = census(d)
        print(d, observed)
        require(observed == 162*d**5 - 282*d**4 + 222*d**3 - 189*d**2 + 66*d)
        differences.append(observed)
    leading = []
    while differences:
        leading.append(differences[0])
        differences = [b-a for a, b in zip(differences, differences[1:])]
    print("Forward differences at m=0:", *leading)


if __name__ == "__main__":
    main()

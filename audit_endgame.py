"""Independent finite checks for the last deductions of Theorem 3 and Corollary 4.

No verifier imports or JSON data. Graphs are sets of unordered pairs. Use the
integer coding only to compare their names with the paper.
"""

from collections import Counter
from itertools import combinations, permutations, product

C = frozenset(range(6))
PAIRS = tuple(map(frozenset, combinations(range(6), 2)))
TRIPLES = [frozenset(t) for t in combinations(range(6), 3)]
A, B = TRIPLES[:2]  # 012, 013


def need(test, *context):
    if not test:
        raise ValueError(context)


def code(edges):
    return sum(2 ** PAIRS.index(edge) for edge in edges)


def decode(n):
    return frozenset(edge for i, edge in enumerate(PAIRS) if (n // 2**i) % 2)


def crossing(P, edge):
    return len(P & edge) == 1


def triangles(P):
    return frozenset(e for e in PAIRS if not crossing(P, e))


def matchings():
    for k in range(4):
        for edges in combinations(PAIRS, k):
            if len(frozenset().union(*edges)) == 2 * k:
                yield frozenset(edges)


MATCH = list(matchings())
TWO = {triangles(P): P for P in TRIPLES if 0 in P}
FULL = [m for m in MATCH if len(m) == 3]


def encoding():
    need(len(MATCH) == 76 and len(TWO) == 10 and len(FULL) == 15)
    final = [min(code(m) for m in MATCH if len(m) == k) for k in range(4)]
    final.append(min(map(code, TWO)))
    need(final == [0, 1, 36, 656, 5905])
    five_cycle = (0, 3, 2, 1, 4)
    need(decode(684) == {frozenset((five_cycle[i - 1], five_cycle[i])) for i in range(5)})
    for m in [4060, 2012, 1884, 1880, 920]:
        graph = decode(m)
        cuts = [P for P in TRIPLES if 0 in P and all(crossing(P, e) for e in graph)]
        degrees = sorted(sum(i in e for e in graph) for i in C)
        need(cuts == ([A, B] if m == 920 else [A]), m, cuts)
        need(degrees == {4060: [3] * 6, 2012: [2] * 2 + [3] * 4,
                         1884: [2] * 4 + [3] * 2, 1880: [2] * 6,
                         920: [1] * 2 + [2] * 4}[m], m)
    print("Final masks from unlabelled shapes:", final)


def square():
    # If both signs for Q and T agree, reversals preserve their symmetric
    # difference. Check every possible membership pattern directly.
    cases = 0
    for P, Q in ((A, B), (B, A)):
        for edge in PAIRS:
            if not crossing(P, edge) or len(edge & (P ^ Q)) != 1:
                continue
            T = P ^ edge
            need(len(T) == 3 and len(T ^ Q) == 2)
            for i, j in product(C, repeat=2):
                if i in (Q ^ T) and ((i in Q) == (j in Q)) == ((i in T) == (j in T)):
                    need((i in P) == (j in P), P, Q, edge, i, j)
            cases += 1
    need(cases == 8)
    # No opposite signs among exclusive rows, after orienting both negative.
    # A row counted below can hit the same joint class as the reference
    # exactly when its two signs are positive.
    for S in (A & B, A - B):
        for i, j in product(S, C):
            for sign_a, sign_b in ((1, 1), (-1, -1), (-1, 0), (0, -1)):
                if all(not sign or ((i in P) == (j in P)) == (sign == 1)
                       for P, sign in ((A, sign_a), (B, sign_b))):
                    need((j in S) == (sign_a == sign_b == 1))
    need(len(A & B) != len(A - B))
    print("Square: 8 saturation cases and both joint classes checked.")


def allowed(m):
    # All orientations. Only perfect matchings and two triangles forbid loops.
    cells = {p for e in m for p in permutations(e)}
    if len(m) < 3:
        cells.update((i, i) for i in C)
    return cells


def candidates(root, others):
    for a, b in product(others, repeat=2):
        if any(len(e | f | g) == 6 for e, f, g in product(root, a, b)):
            continue
        first, second = allowed(a), allowed(b)
        columns = [(i, j, k) for i, j in allowed(root) for k in C
                   if (i, k) in first and (j, k) in second]
        if any({v[h] for v in columns} != C for h in range(3)):
            continue
        for m, (h, l) in zip((root, a, b), combinations(range(3), 2)):
            directed = {(v[h], v[l]) for v in columns}
            if any(not any(p in directed for p in permutations(e)) for e in m):
                break
            if len(m) <= 3 and any((j, i) not in directed for i, j in directed):
                break  # every nonloop edge of a matching is a bridge
        else:
            yield columns


def endgame():
    # We keep supersets of possible columns. Each must already force a sign
    # or a permutation. There is no need to assume a deterministic colouring.
    signs = Counter()
    root = triangles(A)
    for columns in candidates(root, MATCH + list(TWO)):
        values = {(i in A) == (k in A) for i, j, k in columns}
        need(len(values) == 1, columns)
        signs[values.pop()] += 1
    need(set(signs) == {False, True})
    print("Two triangles: 86^2 labelled comparisons, same/opposite:",
          signs[True], signs[False])

    root = frozenset(map(frozenset, ((0, 1), (2, 3), (4, 5))))
    actions = Counter()
    for columns in candidates(root, MATCH):
        mapping = {(i // 2, k // 2) for i, j, k in columns}
        need(len(mapping) == 3, columns)
        p = tuple(dict(mapping)[i] for i in range(3))
        need(all(p[p[i]] == i for i in range(3)), columns)
        actions[p] += 1
    need(len(actions) == 4)
    for u, v in permutations(range(3), 2):
        need(sum(p[u] == v for p in actions) == 1)
    transpositions = set(actions) - {(0, 1, 2)}
    for p, q in permutations(transpositions, 2):
        relation = {(p[i], q[i]) for i in range(3)}
        need(all((v, u) not in relation for u, v in relation))
    print("Perfect matching: 76^2 labelled comparisons, action counts:",
          sorted(actions.items()))
    print("All 6 ordered products of distinct transpositions forbid reversal.")


def threshold(h, extra):
    """Build the split explicitly. The extra vertices all go on side 1."""
    m = 3 * h + 1
    n = 2 * m + extra

    def colour(x, y):  # x < y
        opposite = x < m <= y
        if y >= 2 * m:
            return 3 * int(opposite) + (x % m) % 3
        if opposite:
            return 3 + ((y - x) % m) % 3
        if h % 2 == 0:
            return (min(y - x, m - y + x) - 1) % 3
        # Round-robin on Z/(3h) plus an extra point, with h odd.
        i, j = x % m, y % m
        r = 2 * i if j == m - 1 else i + j
        return (r % (m - 1)) % 3

    graph = [[-1] * n for _ in range(n)]
    for x, y in combinations(range(n), 2):
        graph[x][y] = graph[y][x] = colour(x, y)
    for x, row in enumerate(graph):
        counts = Counter(row)
        need(counts[-1] == 1 and min(counts[c] for c in C) >= h, h, extra, x)
        for y, c in enumerate(row):
            if x != y:
                need(c in C and (c >= 3) == ((x < m) != (y < m)))
        if not extra:
            need(sorted(counts[c] for c in C) == [h] * 5 + [h + 1])
    need((n - 1) // 6 == h + int(extra == 5))
    if h == 1:
        # Enumerate rainbow paths directly and test the closing edge.
        def extend(path, used):
            if len(path) == 6:
                need(graph[path[0]][path[-1]] in used, path)
                return
            for y, c in enumerate(graph[path[-1]]):
                if y not in path and c not in used:
                    extend(path + [y], used | {c})
        for x in range(n):
            extend([x], set())


if __name__ == "__main__":
    encoding()
    square()
    endgame()
    for h, extra in product(range(1, 17), range(6)):
        threshold(h, extra)
    print("Corollary 4: 96 splits, h=1..16, extra=0..5. Direct cycles for h=1.")

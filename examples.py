"""Small independent examples. None of the counts is used by verify.py.

The balanced construction is due to OpenAI Codex and Cinna Davis.
Compare a perfect cut on one more vertex, as in the threshold corollary.
"""

from collections import Counter
from itertools import combinations, permutations
from math import comb

from scores import need

PALETTE = range(6)


def colour_matrix(n):
    return [[-1] * n for _ in range(n)]


def put(graph, x, y, colour):
    need(x != y and graph[x][y] < 0 and colour in PALETTE)
    graph[x][y] = graph[y][x] = colour


def factor(graph, selected, h, first):
    """Split a 3h-regular graph into three h-regular classes, h even."""
    n = len(graph)
    unused = [set() for _ in range(n)]
    for x, y in selected:
        unused[x].add(y)
        unused[y].add(x)
    need(all(len(v) == 3 * h for v in unused))
    out = [set() for _ in range(n)]
    for root in range(n):
        while unused[root]:
            x = root
            while unused[x]:
                y = min(unused[x])
                unused[x].remove(y)
                unused[y].remove(x)
                out[x].add(y)
                x = y
            need(x == root)
    need(all(len(v) == 3 * h // 2 for v in out))

    def augment(x, seen, source):
        for y in sorted(out[x]):
            if y in seen:
                continue
            seen.add(y)
            if source[y] == -1 or augment(source[y], seen, source):
                source[y] = x
                return True
        return False

    for f in range(3 * h // 2):
        source = [-1] * n
        for x in range(n):
            need(augment(x, set(), source))
        for y, x in enumerate(source):
            out[x].remove(y)
            put(graph, x, y, first + f // (h // 2))


def balanced(h):
    need(h > 0 and h % 2 == 0)
    m = 3 * h
    graph = colour_matrix(2 * m + 1)
    edges = set(combinations(range(2 * m + 1), 2))
    cut = {(x, y) for x in range(m) for y in range(m, 2 * m + 1)}
    J = cut - {(i, i + m) for i in range(m)}
    J |= {(i + m, i + m + 1) for i in range(0, m, 2)}
    need(len(J ^ cut) == 9 * h // 2)
    factor(graph, J, h, 3)
    factor(graph, edges - J, h, 0)
    return graph


def perfect_cut(h):
    # We use the even h branch of the corollary.
    need(h > 0 and h % 2 == 0)
    size = 3 * h + 1
    graph = colour_matrix(2 * size)
    for x, y in combinations(range(2 * size), 2):
        if x < size <= y:
            c = 3 + (y - x) % size % 3
        else:
            c = (min(y - x, size - (y - x)) - 1) % 3
        put(graph, x, y, c)
    return graph


def min_degree(graph):
    return min(Counter(row)[c] for row in graph for c in PALETTE)


def count_direct(graph):
    """One cyclic order modulo reversal and rotation, for tiny orders."""
    n = len(graph)
    answer = 0
    for v in combinations(range(n), 6):
        for p in permutations(v[1:]):
            if p[0] < p[-1]:
                order = (v[0],) + p
                answer += len({graph[order[j - 1]][order[j]] for j in PALETTE}) == 6
    return answer


def trace_six(graph, subset):
    # For symmetric adjacency A, tr(A^6) = sum_ij (A^3_ij)^2.
    neighbors = [
        [j for j, c in enumerate(row) if c >= 0 and subset >> c & 1] for row in graph
    ]
    masks = [sum(1 << j for j in nbs) for nbs in neighbors]
    square = [[(u & v).bit_count() for v in masks] for u in masks]
    return sum(sum(row[j] for j in nbs) ** 2 for row in square for nbs in neighbors)


def count(graph):
    # Inclusion-exclusion counts rainbow closed walks on six positions.
    walks = sum((-1) ** s.bit_count() * trace_six(graph, s) for s in range(64))
    # A repeated vertex must be antipodal. Two antipodal repetitions
    # repeat an edge. A single repetition joins two directed triangles.
    bow = 0
    for x, row in enumerate(graph):
        triangles = Counter()
        for y, z in combinations((v for v in range(len(row)) if v != x), 2):
            colours = {row[y], row[z], graph[y][z]}
            if len(colours) == 3:
                triangles[sum(1 << c for c in colours)] += 2
        bow += sum(v * triangles[63 ^ p] for p, v in triangles.items())
    simple = walks - 3 * bow
    need(simple >= 0 and simple % 12 == 0)
    return simple // 12


def main():
    print(" d    n   balanced cycles   perfect cut on n+1")
    for d in (2, 4, 6, 8, 10):
        g, cut = balanced(d), perfect_cut(d)
        n = len(g)
        need(n == 6 * d + 1 and len(cut) == n + 1)
        need(min_degree(g) == min_degree(cut) == d)
        r, s = count(g), count(cut)
        need(r <= 540 * d**5 and s == 0)
        if d == 2:
            need((count_direct(g), count_direct(cut)) == (r, s))
            need(comb(n, 6) * 60 == 102960)
        print(f"{d:2}  {n:3}   {r:15}   {s:18}")


if __name__ == "__main__":
    main()

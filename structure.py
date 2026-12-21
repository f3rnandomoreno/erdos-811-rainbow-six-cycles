"""Finite deductions for the structure lemma, using only the Python standard library."""

from functools import lru_cache
from itertools import combinations, permutations, product

C = range(6)
EDGES = list(combinations(C, 2))
BITS = [
    [1 << (EDGES.index(tuple(sorted((i, j)))) if i != j else 15 + i) for j in C]
    for i in C
]
ALL = (1 << 15) - 1
LOOPS = 63 << 15
REPS = (
    4060,
    2012,
    1884,
    5907,
    760,
    1880,
    5905,
    632,
    662,
    684,
    692,
    920,
    60,
    106,
    120,
    616,
    657,
    7,
    35,
    37,
    44,
    656,
    36,
    3,
    1,
    0,
)
PERMS = list(permutations(C))


def require(truth, *context):
    if not truth:
        raise RuntimeError(context)


def bits(m):
    while m:
        yield m & -m
        m &= m - 1


def submasks(m):
    d = m
    while d:
        yield d
        d = (d - 1) & m
    yield 0


def cut(colors):
    return sum(
        1 << j for j, (a, b) in enumerate(EDGES) if (a in colors) != (b in colors)
    )


A, B = cut((0, 1, 2)), cut((0, 1, 3))
require((A, B) == (4060, 13242))


def rename(m, p):
    return sum(BITS[p[i]][p[j]] for h, (i, j) in enumerate(EDGES) if m >> h & 1)


CLASSES = {rename(m, p): m for m in REPS for p in PERMS}
FAMILY = {m: sorted(a for a, r in CLASSES.items() if r == m) for m in REPS}


def union_table(entry):
    seq = [0]
    for v in entry:
        seq += [v | q for q in seq]
    return seq


@lru_cache(maxsize=256)
def ban(m):
    """ban(m)[a] permits all edges b not completing a rainbow perfect matching."""
    bad = [0] * 15
    for i, (p, q) in enumerate(EDGES):
        for j, (r, s) in enumerate(EDGES):
            rest = set(C) - {p, q, r, s}
            if len(rest) == 2:
                e, f = rest
                if m & BITS[e][f]:
                    bad[i] |= 1 << j
    return [ALL ^ b for b in union_table(bad)]


def autos(m, trigger):
    for p in PERMS:
        if rename(m, p) != m:
            continue
        if trigger is not None:
            i, j, k = trigger
            if (p[i], p[j], p[k]) != (i, j, k):
                continue
        yield p


# Each of the 720 permutations corresponds to one bit.
MATCH = [[0] * 6 for i in C]
for index, perm in enumerate(PERMS):
    for i, j in enumerate(perm):
        MATCH[i][j] |= 1 << index
FULL = (1 << len(PERMS)) - 1


class Columns:
    """A support is represented by a bit set of columns."""

    def __init__(self, cols, mandatory):
        self.cols = cols
        self.all = (1 << len(cols)) - 1
        self.req = []
        self.pairs = {}
        if not cols:
            return
        n = len(cols[0])
        for h, k in combinations(range(n), 2):
            cells = {}
            for i, c in enumerate(cols):
                key = c[h], c[k]
                cells[key] = cells.get(key, 0) | (1 << i)
            self.pairs[h, k] = [
                (cells.get((i, j), 0), MATCH[i][j]) for i, j in product(C, repeat=2)
            ]
        for h, k, d in mandatory:
            for e in bits(d):
                self.req.append(
                    sum(1 << i for i, c in enumerate(cols) if BITS[c[h]][c[k]] == e)
                )

    def support(self, mask):
        return mask and all(mask & r for r in self.req)

    def filter(self, mask):
        """Remove cells not in a perfect matching of a two-coordinate projection."""
        while mask:
            old = mask
            for cells in self.pairs.values():
                # Exclude permutations using a missing cell. An absent cell in
                # the original projection must also be excluded.
                p = FULL
                for pos, match in cells:
                    if not pos & mask:
                        p &= ~match
                if not p:
                    return 0
                for pos, match in cells:
                    if pos & mask and not p & match:
                        mask &= ~pos
            if not self.support(mask):
                return 0
            if mask == old:
                return mask
        return 0


def local(instance):
    return bool(instance.support(instance.all) and instance.filter(instance.all))


@lru_cache(None)
def neighbours(m):
    return tuple(tuple(j for j in C if BITS[i][j] & m) for i in C)


def assignments(m, a, b, loop):
    return [
        (i, j, k)
        for i in C
        for j in neighbours(m + (loop << 15))[i]
        for k in neighbours(a + LOOPS)[i]
        if BITS[j][k] & (b + LOOPS)
    ]


def root3(m, a, b, loop, trigger):
    cols = assignments(m, a, b, loop)
    required = [(0, 1, m), (0, 2, a), (1, 2, b)]
    v = Columns(cols, required)
    if trigger is not None:
        v.req.append(sum(1 << i for i, c in enumerate(cols) if c == trigger))
    return v


def rows(m, loop, trigger=None, mixed=(), forbidden=()):
    """Enumerate labelled supports for xz and yz up to the fixing group of xy."""
    allowed = {q for q, h in CLASSES.items() if h not in forbidden}
    if trigger:
        i, j, k = trigger
        require(i == j)
        allowed = {q for q in allowed if BITS[i][k] & (q + LOOPS)}
    for palette in mixed:
        allowed = {q for q in allowed if palette & q}
    group = list(autos(m, trigger))
    images = {q: [rename(q, p) for p in group] for q in allowed}
    allow = ban(m)
    for a in sorted(allowed):
        if a != min(images[a]):
            continue
        for b in submasks(allow[a]):
            if b < a or b not in allowed:
                continue
            if any(
                (min(u, v), max(u, v)) < (a, b) for u, v in zip(images[a], images[b])
            ):
                continue
            v = root3(m, a, b, loop, trigger)
            if local(v):
                yield a, b


def maximal(m, a, b):
    # Three upper bounds on xu, yu, zu, maximal under all three constraints.
    bm, ba, bb = ban(m), ban(a), ban(b)
    for r in range(1 << 15):
        s0, t0 = bm[r], ba[r]
        if bm[s0] & ba[t0] != r:
            continue
        for s in submasks(s0):
            t = t0 & bb[s]
            if s0 & bb[t] == s and bm[s] & ba[t] == r:
                yield r, s, t


def extensions(root, limits):
    """Extend every base column with a free colour. Intersect the masks permitted
    by a new vertex, then alternate matching tests and completeness in that colour."""
    cols = [base + (i,) for base in root.cols for i in C]
    test = Columns(cols, [])
    block = [63 << (6 * i) for i in range(len(root.cols))]
    test.req = [sum(block[u.bit_length() - 1] for u in bits(mask)) for mask in root.req]
    tables = []
    for h in range(len(root.cols[0])):
        pos = [0] * 21
        for i, col in enumerate(cols):
            pos[BITS[col[h]][col[-1]].bit_length() - 1] |= 1 << i
        tables.append((sum(pos[15:]), union_table(pos[:15])))
    rows = set()
    for profile in limits:
        mask = test.all
        for p, (loops, key) in zip(profile, tables):
            mask &= key[p & ALL] | (loops if p & LOOPS else 0)
        if test.support(mask):
            rows.add(mask)
    while rows:
        union = 0
        for mask in rows:
            union |= mask
        full = sum(m for m in block if m & union == m)
        if not test.support(full):
            return False
        larger = rows
        rows = {test.filter(mask & full) for mask in rows if test.support(mask & full)}
        rows.discard(0)
        if rows == larger:
            return True
    return False


def four(m, a, b, loop, trigger, mixed):
    v = root3(m, a, b, loop, trigger)
    if m == 920 and mixed:
        # The preceding diagonal tests have eliminated all loops on a 920 support.
        cols = [
            (i, j, h)
            for i, j, h in v.cols
            if (i != h or CLASSES[a] != 920) and (j != h or CLASSES[b] != 920)
        ]
        v = Columns(cols, [(0, 1, m), (0, 2, a), (1, 2, b)])
        if not v.support(v.all):
            return False
    return extensions(
        v, ((p + LOOPS, q + LOOPS, r + LOOPS) for p, q, r in maximal(m, a, b))
    )


def stage(m, loop, trigger=None, mixed=(), forbidden=(), leave=False):
    candidates = list(rows(m, loop, trigger, mixed, forbidden))
    print("Stage", m, loop, trigger, mixed, len(candidates), flush=True)
    if leave:
        return candidates
    for a, b in candidates:
        require(not four(m, a, b, loop, trigger, mixed), m, a, b, trigger)


def structure():
    for m in (4060, 2012, 1884):
        stage(m, 0, mixed=(A,))
    larger = (4060, 2012, 1884)
    left = stage(1880, 63, (0, 0, 4), forbidden=larger, leave=True)
    print("Forward to fourth-vertex lemma", left, flush=True)
    require(left == [(1112, 28715)], left)
    stage(1880, 0, mixed=(A,), forbidden=larger)
    larger = larger + (1880,)
    stage(920, 63, (2, 2, 3), forbidden=larger)
    stage(920, 51, (0, 0, 2), forbidden=larger)
    stage(920, 0, mixed=(A, B), forbidden=larger)


def exclusive(P, Q):
    # The first comparison crosses P. The second stays within P and must
    # contain an edge across Q, or the row would also respect Q.
    for a in FAMILY[656] + FAMILY[920]:
        if a & P != a:
            continue
        if CLASSES[a] == 920:
            e = {i for i in C if len(neighbours(a)[i]) == 1}
            require(len(e) == 2)
            if len(e & {2, 3}) == 1:
                # The saturation argument in the proof gives a common P.
                continue
        for b in submasks(ban(920)[a] & (ALL ^ P)):
            if not b & Q:
                continue
            cols = [
                (i, j, k)
                for i in C
                for j in neighbours(920)[i]
                for k in neighbours(a)[i]
                if BITS[j][k] & (b + LOOPS)
            ]
            if local(Columns(cols, [(0, 1, 920), (0, 2, a), (1, 2, b)])):
                yield a, b


def opposite(a, b, r, s):
    # xy=920, xz=a crosses A, yz=b stays within A.
    # yu=s crosses B, xu=r stays within B.
    t = ban(a)[r] & ban(b)[s]
    cols = [
        (i, j, k, l)
        for i in C
        for j in neighbours(920)[i]
        for k in neighbours(a)[i]
        if BITS[j][k] & (b + LOOPS)
        for l in neighbours(s)[j]
        if BITS[i][l] & (r + LOOPS) and BITS[k][l] & (t + LOOPS)
    ]
    base = Columns(cols, [(0, 1, 920), (0, 2, a), (1, 2, b), (0, 3, r), (1, 3, s)])
    return local(base)


def incompatibility():
    first = list(exclusive(A, B))
    second = list(exclusive(B, A))
    print("Exclusive triples in opposite orientations", len(first), len(second))
    for a, b in first:
        for s, r in second:
            require(not opposite(a, b, r, s), a, b, r, s)


if __name__ == "__main__":
    structure()
    incompatibility()
    print("All conditional structure checks passed.")

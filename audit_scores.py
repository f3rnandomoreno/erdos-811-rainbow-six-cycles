"""Independent certificate verification without importing the primary checker."""

import json
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path

DATA = Path(__file__).resolve().parent
C = tuple(range(6))
PAIR_ORDER = "01 02 03 04 05 12 13 14 15 23 24 25 34 35 45"
E = tuple(tuple(map(int, x)) for x in PAIR_ORDER.split())
LABELS = E + tuple((i, i) for i in C)
PAIR = {(i, j): LABELS.index(tuple(sorted((i, j)))) for i, j in product(C, repeat=2)}
FLAG = {(i, j): (1 << PAIR[i, j]) if i != j else 0 for i, j in PAIR}
PERMS = list(permutations(C))
GEN = [
    p
    for p in PERMS
    if sum(i != v for i, v in enumerate(p)) == 2
    and sum(abs(i - v) for i, v in enumerate(p)) == 2
]
FULL = 32767
SPECIAL = {684, 920, 1880, 1884, 2012, 4060}
FZ = {2012, 4060, 1884}
LZ = {5905, 656}
PHASES = [
    ([5907], [5907]),
    ([760, 5905], [760]),
    ([5905, 662, 692], [662]),
    ([5905, 60, 692], [692]),
    ([5905, 60, 106, 657], [106, 657]),
    ([5905, 656, 37, 60], [37, 60]),
    ([5905, 656, 7], [7]),
    ([5905, 656], [5905, 656, 632, 616, 120, 35, 44, 3]),
]
FINAL = {0, 1, 36, 656, 5905}
HARD = {(684, 1336, 2164): (5, 5, 0), (1880, 1112, 28715): (0, 0, 4)}
TOTAL = Counter()


def require(t, *detail):
    if not t:
        raise ValueError(detail)


def strict_object(pairs):
    require(len(pairs) == len(dict(pairs)), "duplicate JSON key")
    return dict(pairs)


def load(name):
    records = json.loads((DATA / name).read_text(), object_pairs_hook=strict_object)

    def walk(v):
        if type(v) is list or type(v) is dict:
            for x in v if type(v) is list else v.values():
                walk(x)
        else:
            require(type(v) is int, name, "noninteger", v)

    walk(records)
    return records


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def relabel(x, p):
    return sum(FLAG[p[E[h][0]], p[E[h][1]]] for h in bits(x))


def orbits():
    classes = {}
    unseen = set(range(32768))
    while unseen:
        m = min(unseen)
        found, stack = {m}, [m]
        while stack:
            a = stack.pop()
            for s in GEN:
                b = relabel(a, s)
                if b not in found:
                    found.add(b)
                    stack.append(b)
        classes[m] = found
        unseen.difference_update(found)
        require(len(found) * len(stab(m)) == 720, m, "orbit-stabilizer")
    require(len(classes) == 156 and sum(map(len, classes.values())) == 32768)
    return classes


@cache
def stab(m):
    return tuple(p for p in PERMS if relabel(m, p) == m)


# Forbidden matchings of pairs of colours.
MATCH = [
    t for t in permutations(range(15), 3) if len(set(E[t[0]] + E[t[1]] + E[t[2]])) == 6
]
require(len(MATCH) == 90)


@cache
def blocked(m):
    d = [0] * 15
    for i, j, k in MATCH:
        if m >> i & 1:
            d[j] |= 1 << k
    return d


# Bron-Kerbosch. Vertices (row, edge) in one row are pairwise adjacent.
# Only forbidden completions lose adjacency between different rows.
def maximal(ms):
    n = 2 if len(ms) == 1 else 3
    size = 15 * n
    universe = (1 << size) - 1
    adj = [universe ^ (1 << v) for v in range(size)]
    for (i, j), m in zip(combinations(range(n), 2), ms):
        for h, x in enumerate(blocked(m)):
            adj[15 * i + h] &= ~(x << (15 * j))
            adj[15 * j + h] &= ~(x << (15 * i))

    def visit(R, P, X):
        if P == 0:
            if X == 0:
                yield tuple((R >> k) & FULL for k in range(0, size, 15))
            return
        pivot = max(bits(P | X), key=lambda v: (P & adj[v]).bit_count())
        for v in bits(P & ~adj[pivot]):
            one = 1 << v
            yield from visit(R | one, P & adj[v], X & adj[v])
            P &= ~one
            X |= one

    yield from visit(0, universe, 0)


def can(m, i, j):
    return i == j or bool(m & FLAG[i, j])


def columns(ms):
    n = 2 if len(ms) == 1 else 3
    ix = list(combinations(range(n), 2))
    return [
        s
        for s in product(C, repeat=n)
        if all(can(m, s[i], s[j]) for (i, j), m in zip(ix, ms))
    ]


def has_extension(e, a, b):
    i, j = e
    return any(can(a, i, k) and can(b, j, k) for k in C)


def first_pairs(m):
    ans = set()
    for a, b in maximal((m,)):
        TOTAL["first_raw_ordered"] += 1
        if all(has_extension(E[h], a, b) or has_extension(E[h], b, a) for h in bits(m)):
            ans.add((a, b))
    return ans


def downward(caps, classes):
    fam = set().union(*(classes[k] for k in caps))
    for i in range(15):
        fam |= {k & ~(1 << i) for k in fam}
    return sorted(fam)


# Process all ordered pairs in H x H.
# Row bits index elements of H. Test every candidate against the
# mandatory edges and balance across cuts.
def final_pairs(m, H, ordered, bridges=True):
    n = len(H)
    idx = {a: i for i, a in enumerate(H)}
    U = (1 << n) - 1
    contain = [sum(1 << j for j, a in enumerate(H) if a >> i & 1) for i in range(15)]

    def supersets(a):
        u = U
        for h in bits(a):
            u &= contain[h]
        return u

    def subsets(a):
        u = U
        for h in bits(FULL ^ a):
            u &= ~contain[h]
        return u

    def feasible(a):
        u = U
        for h in bits(a):
            for f in bits(blocked(m)[h]):
                u &= ~contain[f]
        return u

    bigger = {a: supersets(a) for a in H}
    smaller = {a: subsets(a) for a in H}
    possible = {a: feasible(a) for a in H}
    bridge = set()
    if bridges:
        for subset in range(1, 63):
            cut = [
                h for h in bits(m) if ((subset >> E[h][0]) ^ (subset >> E[h][1])) & 1
            ]
            if len(cut) == 1:
                bridge.add(cut[0])

    def extend(i, j, a):
        u = 0
        for k in C:
            if can(a, i, k):
                u |= U if j == k else contain[PAIR[j, k]]
        return u

    def valid(a):
        v = possible[a]
        for h in bits(m):
            i, j = E[h]
            x, y = extend(i, j, a), extend(j, i, a)
            v &= (x & y) if h in bridge else (x | y)
        return v

    validsets = {a: valid(a) for a in H}
    covered = [0] * n
    for a, b in ordered:
        require(a in idx and b in idx, m, "outside family", a, b)
        require(validsets[a] >> idx[b] & 1, m, "bad pair", a, b)
        require(
            (bigger[a] & possible[b]) == 1 << idx[a]
            and (bigger[b] & possible[a]) == 1 << idx[b],
            m,
            "not maximal",
            a,
            b,
        )
        for ia in bits(smaller[a]):
            covered[ia] |= smaller[b]
    TOTAL["H2_ordered"] += n * n
    for a, w in zip(H, covered):
        lost = validsets[a] & ~w
        if lost:
            raise ValueError((m, "uncovered pair", a, H[next(bits(lost))]))
        TOTAL["H2_necessary"] += validsets[a].bit_count()


def decode(record):
    m = record["m"]
    weights = {}
    for id_, value in record["g"]:
        require(0 <= id_ < 126)
        i, j = LABELS[id_ // 6]
        k = id_ % 6
        for p in stab(m):
            for s in [(p[i], p[j], p[k]), (p[j], p[i], p[k])]:
                require(weights.setdefault(s, value) == value, m, "score orbit", s)
    return weights


def check(record, H=None, bridges=True):
    m = record["m"]
    is_zero = m in (FZ if H is None else LZ)
    c5 = H is None and m == 684
    prefix = "first" if H is None else "last"
    g = decode(record)
    cols = columns((m,))
    means = {(i, j): sum(g.get((i, j, k), 0) for k in C) for i, j in cols}
    require(max(means.values()) <= 0, m, "positive mean")
    if is_zero:
        require(max(means[i, i] for i in C) < 0, m, "diagonal mean")
    neg = any(v < 0 and i != j for (i, j), v in means.items())
    seen = set()
    tight = set()
    for a, b, *d in record["q"]:
        require(
            0 <= a <= FULL and 0 <= b <= FULL and len(d) == 18 and sum(d) >= 0,
            m,
            "potential",
        )
        TOTAL[prefix + "_q"] += 1
        # Transport all three blocks of potentials explicitly, then
        # check each ordered pair with the target colours.
        for p in stab(m):
            A, B = relabel(a, p), relabel(b, p)
            x, y, z = ([v for _, v in sorted(zip(p, d[l : l + 6]))] for l in (0, 6, 12))
            for u, v, r, s in [(A, B, x, y), (B, A, y, x)]:
                if (u, v) in seen:
                    continue
                seen.add((u, v))
                sat = 0
                for i, j in cols:
                    for k in C:
                        if not (can(u, i, k) and can(v, j, k)):
                            continue
                        delta = g.get((i, j, k), 0) - r[i] - s[j] - z[k]
                        TOTAL[prefix + "_inequalities"] += 1
                        require(delta >= 0, m, "slack", u, v, i, j, k)
                        if delta == 0:
                            sat |= FLAG[i, j]
                if sum(d) == 0 and sat == m:
                    tight.add((u, v))
    if H is None:
        expected = first_pairs(m)
        require(seen == expected, m, "first coverage", expected - seen, seen - expected)
    else:
        final_pairs(m, H, seen, bridges)
    require(is_zero or c5 or neg or not tight, m, "missing exclusion")
    if not is_zero and not c5:
        TOTAL[prefix + ("_by_neg_mean" if neg else "_by_slack")] += 1
    TOTAL[prefix + "_ordered"] += len(seen)
    TOTAL[prefix + "_unordered"] += len({tuple(sorted(x)) for x in seen})
    return tight


def all_demands(ms, cols, trigger):
    if trigger not in cols:
        return False
    for (x, y), m in zip(combinations(range(3), 2), ms):
        present = 0
        for s in cols:
            present |= FLAG[s[x], s[y]]
        if present != m:
            return False
    return True


# Delete cells by finding tight Hall sets.
def supported(ms, trigger, original):
    cols = original
    while True:
        old = len(cols)
        for i, j in combinations(range(3), 2):
            for left in range(1, 64):
                right = 0
                for s in cols:
                    if left >> s[i] & 1:
                        right |= 1 << s[j]
                if right.bit_count() < left.bit_count():
                    return False
                if right.bit_count() == left.bit_count():
                    cols = [
                        s for s in cols if left >> s[i] & 1 or not right >> s[j] & 1
                    ]
        if old == len(cols):
            return all_demands(ms, cols, trigger)


def cycle5(classes, pool, tight):
    ms = (684, 1336, 2164)
    trigger = HARD[ms]
    require(all(can(ms[0], 5, i) == (i == 5) for i in C))
    labels = set().union(*(classes[m] for m in pool))
    candidates = {m for m in labels if can(m, 0, 5)}
    allowed = {
        (relabel(a, p), relabel(b, p))
        for a, b in [ms[1:], ms[1:][::-1]]
        for p in stab(ms[0])
        if p[0] == 0 and p[5] == 5
    }
    reached = set()
    survivors = set()
    for u, v in tight:
        for a, b in product(
            [a for a in candidates if a | u == u], [b for b in candidates if b | v == v]
        ):
            if (a, b) in reached:
                continue
            reached.add((a, b))
            triple = (684, a, b)
            cols = columns(triple)
            if all_demands(triple, cols, trigger):
                TOTAL["c5_with_demands"] += 1
                if supported(triple, trigger, cols):
                    survivors.add((a, b))
    require(survivors == allowed and survivors, "C5", survivors, allowed)
    print("C5 ordered covers", sorted(tight))
    print("C5 ordered candidates", len(reached), "survivors", sorted(survivors))


def four(record):
    ms, t, g = tuple(record["ms"]), tuple(record["trigger"]), record["g"]
    require(HARD[ms] == t)
    cols = columns(ms)
    require(len(g) == 6 * len(cols))
    means = [sum(g[6 * i : 6 * i + 6]) for i in range(len(cols))]
    require(max(means) < 0, ms, "mean")
    data = {tuple(x[:3]): x[3:] for x in record["q"]}
    require(len(data) == len(record["q"]))
    raw = terms = 0
    for star in maximal(ms):
        raw += 1
        available = []
        letters = set()
        extensions = []
        for index, s in enumerate(cols):
            for l in C:
                if all(can(star[i], s[i], l) for i in range(3)):
                    extensions.append((index, s, l))
                    letters.add(l)
                    available.append(s)
        if len(letters) < 6 or not all_demands(ms, available, t):
            continue
        d = data.pop(star)
        require(len(d) == 24 and sum(d) >= 0, ms, "potential", star)
        for index, s, l in extensions:
            terms += 1
            require(
                sum(d[6 * n + c] for n, c in enumerate(s + (l,))) <= g[6 * index + l],
                ms,
                "slack",
                star,
                s,
                l,
            )
    require(not data, ms, "unused", data.keys())
    print(
        "Four",
        ms,
        "columns",
        len(cols),
        "means",
        min(means),
        max(means),
        "raw",
        raw,
        "filtered",
        len(record["q"]),
        "terms",
        terms,
    )


def audit():
    classes = orbits()
    print("Classes", len(classes), "all labeled", sum(map(len, classes.values())))
    initial = load("initial1.json") + load("initial2.json")
    last = load("last.json")
    records = {r["m"]: r for r in initial}
    require(len(records) == len(initial) and records.keys() <= classes.keys())
    pool = (classes.keys() - records.keys()) | FZ | {684}
    require(pool == FINAL | SPECIAL | {x for _, targets in PHASES for x in targets})
    for m, record in sorted(records.items()):
        tight = check(record)
        if m == 684:
            covers = tight
    print("After first", sorted(pool))
    cycle5(classes, pool, covers)
    stars = load("four.json")
    require(len(stars) == 2 and {tuple(r["ms"]) for r in stars} == set(HARD))
    for record in stars:
        four(record)
    pool -= SPECIAL
    records = {r["m"]: r for r in last}
    require(
        len(records) == len(last)
        and records.keys() == {m for _, targets in PHASES for m in targets}
    )
    for caps, targets in PHASES:
        H = downward(caps, classes)
        require(
            set().union(*(classes[m] for m in pool)) <= set(H), "pool inclusion", caps
        )
        for m in targets:
            require(m in pool and m in records)
            check(records[m], H)
            if m not in LZ:
                pool.remove(m)
        print("Phase", caps, "|H|", len(H), "left", len(pool))
    require(pool == FINAL)
    print("Final", sorted(pool))
    print(dict(TOTAL))


if __name__ == "__main__":
    audit()

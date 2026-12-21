"""Integer certificate checks for the two-row tests in the paper.

The input scores have no mathematical authority.  We regenerate all graphs,
all relevant maximal extensions and the inequalities to be checked.
Python 3.10+ standard library. Run verify.py to check the theorem.
"""

import json
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

C = range(6)
EDGES = tuple(combinations(C, 2))
PAIRS = EDGES + tuple((i, i) for i in C)
ID = {(i, j): h for h, (i, j) in enumerate(PAIRS)}
ID.update({(j, i): h for h, (i, j) in enumerate(PAIRS)})
BIT = {e: 1 << s for e, s in ID.items() if s < 15}
FULL = (1 << 15) - 1
PERMS = tuple(permutations(C))
BASE = Path(__file__).resolve().parent

# The set after the first 130 exclusions. Masks are minimum orbit elements.
SHORT = {
    0,
    1,
    3,
    7,
    35,
    36,
    37,
    44,
    60,
    106,
    120,
    616,
    632,
    656,
    657,
    662,
    684,
    692,
    760,
    920,
    1880,
    1884,
    2012,
    4060,
    5905,
    5907,
}
SPECIAL = {684, 920, 1880, 1884, 2012, 4060}
FIRST_ZERO = {4060, 2012, 1884}
LAST_ZERO = {5905, 656}
# Downward closure of the left column, certificates for the right column.
PHASES = (
    ((5907,), (5907,)),
    ((760, 5905), (760,)),
    ((5905, 662, 692), (662,)),
    ((5905, 60, 692), (692,)),
    ((5905, 60, 106, 657), (106, 657)),
    ((5905, 656, 37, 60), (37, 60)),
    ((5905, 656, 7), (7,)),
    ((5905, 656), (5905, 656, 632, 616, 120, 35, 44, 3)),
)


def need(test, *where):
    if not test:
        raise ValueError(f"certificate failed at {where}")


def load(name):
    return json.loads((BASE / name).read_text(encoding="utf-8"))


@lru_cache(None)
def edges(mask):
    return tuple(e for e in EDGES if mask & BIT[e])


@lru_cache(None)
def near(mask):
    """Allowed second colours in each row, including all diagonal entries."""
    return tuple(
        (1 << i) | sum(1 << j for j in C if i != j and mask & BIT[i, j]) for i in C
    )


def perm(mask, p):
    return sum(BIT[p[i], p[j]] for i, j in edges(mask))


@lru_cache(None)
def aut(mask):
    return tuple(p for p in PERMS if perm(mask, p) == mask)


@lru_cache(None)
def all_classes():
    table = {}
    for m in range(1 << 15):
        if m not in table:
            for p in PERMS:
                table[perm(m, p)] = m
    need(len(table) == 1 << 15 and len(set(table.values())) == 156, "classes")
    return table


def submasks(mask):
    original = mask
    while mask:
        yield mask
        mask = (mask - 1) & original
    yield 0


def family(maxima):
    return {s for m in maxima for a in {perm(m, p) for p in PERMS} for s in submasks(a)}


def compat(m):
    """B_m[a] is the largest b with no disjoint edges from m,a,b."""
    bad = [0] * 15
    for i, e in enumerate(EDGES):
        for f in edges(m):
            rest = tuple(sorted(set(C).difference(e, f)))
            if len(rest) == 2:
                bad[i] |= BIT[rest]
    B = [FULL]
    for v in bad:
        B += [b & ~v for b in B]
    return B


def bridge(m, e):
    seen = {e[0]}
    for _ in C:
        for f in edges(m ^ BIT[e]):
            if seen.intersection(f):
                seen.update(f)
    return e[1] not in seen


def required(m, H=None):
    """Unordered maximal pairs. With H specified we also use the bridge test."""
    B = compat(m)
    if H is None:
        candidates = ((a, b) for a, b in enumerate(B) if a <= b and B[b] == a)
    else:
        # H is downward closed. Any strict enlargement admits a one-edge step.
        grow = {
            a: sum(BIT[e] for e in EDGES if not a & BIT[e] and (a | BIT[e]) in H)
            for a in H
        }

        @lru_cache(None)
        def maximal(limit):
            return tuple(b for b in H if b & ~limit == 0 and not grow[b] & limit)

        candidates = (
            (a, b) for a in H for b in maximal(B[a]) if a <= b and not grow[a] & B[b]
        )
    checks = [(i, j, H is not None and bridge(m, (i, j))) for i, j in edges(m)]
    for a, b in candidates:
        u, v = near(a), near(b)
        for i, j, both in checks:
            t, t1 = u[i] & v[j], u[j] & v[i]
            if not (t or t1) or (both and not (t and t1)):
                break
        else:
            yield a, b


def expand_weights(m, data):
    """Unrecorded scores are zero. Also allow interchanging i and j."""
    weights = {}
    for key, value in data:
        need(type(key) is int and 0 <= key < 126 and type(value) is int, m, key)
        i, j = PAIRS[key // 6]
        for p in aut(m):
            label = (ID[p[i], p[j]], p[key % 6])
            need(weights.setdefault(label, value) == value, m, "orbit", key)
    return tuple(tuple(weights.get((h, k), 0) for k in C) for h in range(21))


def check_one(record, H=None):
    m = record["m"]
    zero = m in (FIRST_ZERO if H is None else LAST_ZERO)
    c5 = H is None and m == 684
    g = expand_weights(m, record["g"])
    allowed = [(i, j, ID[i, j]) for i in C for j in C if i == j or m & BIT[i, j]]
    for i, j, h in allowed:
        total = sum(g[h])
        need(total <= 0, m, i, j, "column mean")
        if zero and i == j:
            need(total < 0, m, i, "diagonal")
    negative_edge = any(sum(g[ID[e]]) < 0 for e in edges(m))
    covered, possibly_tight = set(), set()
    for a, b, *d in record["q"]:
        need(0 <= a <= FULL and 0 <= b <= FULL and len(d) == 18, m, a, b)
        need(all(type(v) is int for v in [a, b] + d) and sum(d) >= 0, m, a, b)
        # A mandatory edge still in 'strict' has strictly positive slack
        # on every allowed extension in both orientations.
        strict = {ID[e] for e in edges(m)}
        L, R = near(a), near(b)
        for i, j, h in allowed:
            bits = L[i] & R[j]
            while bits:
                k = (bits & -bits).bit_length() - 1
                bits &= bits - 1
                slack = g[h][k] - d[i] - d[6 + j] - d[12 + k]
                need(slack >= 0, m, a, b, i, j, k)
                if slack == 0:
                    strict.discard(h)
        orbit = {tuple(sorted((perm(a, p), perm(b, p)))) for p in aut(m)}
        covered |= orbit
        if sum(d) == 0 and not strict:
            possibly_tight |= orbit
    wanted = set(required(m, H))
    need(covered == wanted, m, "coverage", len(covered), len(wanted))
    if not (zero or c5):
        need(negative_edge or not possibly_tight, m, "no strict inequality")
    return len(wanted), possibly_tight


def index(records, expected):
    by_mask = {r["m"]: r for r in records}
    need(len(by_mask) == len(records) and set(by_mask) == expected, "index")
    return by_mask


def first_stage():
    all_reps = set(all_classes().values())
    need(SHORT <= all_reps, "representatives")
    expected = (all_reps - SHORT) | FIRST_ZERO | {684}
    records = index(load("initial1.json") + load("initial2.json"), expected)
    total = 0
    for m in sorted(expected):
        count, tight = check_one(records[m])
        total += count
        if m == 684:
            covers = tight
    print(
        f"First stage: 156 classes, {total} maximal pairs, {len(SHORT)} classes left."
    )
    return SHORT.copy(), covers


def last_stage(pool):
    need(pool == SHORT - SPECIAL, "input to final stages", pool)
    family_pool = set(pool)
    records = index(load("last.json"), {m for _, rows in PHASES for m in rows})
    total = 0
    for maxima, targets in PHASES:
        H = family(maxima)
        need(family_pool <= H, "family", maxima)
        for m in targets:
            need(m in family_pool, "target", m)
            count, _ = check_one(records[m], H)
            total += count
            if m not in LAST_ZERO:
                family_pool.remove(m)
    need(family_pool == {0, 1, 36, 656, 5905}, "last list")
    print(
        f"Final stages: {total} maximal pairs, surviving masks {sorted(family_pool)}."
    )
    return family_pool

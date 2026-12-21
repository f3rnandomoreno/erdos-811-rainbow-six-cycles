"""Two exceptional three-row supports and their fourth-row certificates."""

from itertools import product

from scores import (
    BIT,
    FULL,
    PERMS,
    C,
    all_classes,
    aut,
    compat,
    edges,
    load,
    near,
    need,
    perm,
    submasks,
)

IX = ((0, 1), (0, 2), (1, 2))
HARD = {684: ((684, 1336, 2164), (5, 5, 0)), 1880: ((1880, 1112, 28715), (0, 0, 4))}


def columns(ms):
    return [
        s
        for s in product(C, repeat=3)
        if all(s[i] == s[j] or m & BIT[s[i], s[j]] for (i, j), m in zip(IX, ms))
    ]


def demands(ms, trigger, cols):
    # Every specified edge in all three graphs is required. Each demand is a
    # bitset of columns. Also require the indicated column up to first-pair swap.
    required = []
    for (i, j), m in zip(IX, ms):
        for e in edges(m):
            required.append(
                sum(
                    1 << r
                    for r, s in enumerate(cols)
                    if tuple(sorted((s[i], s[j]))) == e
                )
            )
    p, q, k = trigger
    required.append(
        sum(1 << r for r, s in enumerate(cols) if (s == (p, q, k) or s == (q, p, k)))
    )
    return required


def viable(ms, trigger):
    # A positive entry of a doubly stochastic matrix lies on a positive
    # permutation. Delete columns whose projection fails this necessary test.
    cols = columns(ms)
    while True:
        n = len(cols)
        for i, j in IX:
            support = {(s[i], s[j]) for s in cols}
            keep = set()
            for p in PERMS:
                if all((t, p[t]) in support for t in C):
                    keep.update(enumerate(p))
            cols = [s for s in cols if (s[i], s[j]) in keep]
        if len(cols) == n:
            return all(demands(ms, trigger, cols))


def isolate_five_cycle(pool, covers):
    # A pair of type 684 always agrees in colour 5 whenever one row gives 5.
    # A third row gives 0 on some such columns, by uniformity in the new row.
    (m, r, s), trig = HARD[684]
    cls = all_classes()
    need(m in pool and all(5 not in e for e in edges(m)), m)
    allowed = {tuple(sorted((perm(r, p), perm(s, p)))) for p in aut(m) if p[0] == 0}
    survivors = set()
    for a0, b0 in covers:
        choices = [
            [a for a in submasks(h) if a & BIT[0, 5] and cls[a] in pool]
            for h in (a0, b0)
        ]
        for a, b in product(*choices):
            ms = (m, a, b)
            if not all(demands(ms, trig, columns(ms))):
                continue
            if viable(ms, trig):
                survivors.add(tuple(sorted((a, b))))
    need(survivors and survivors <= allowed, "C5 branch", survivors)
    print(f"C5: {len(covers)} cover pairs, one orbit after column tests.")


def maximal_stars(ms):
    """All maximal triples of supports from rows x,y,z to the new row."""
    M, A, B = map(compat, ms)
    for r in range(FULL + 1):
        # If s <= M[r] and t <= A[r], then r <= M[M[r]] & A[A[r]]
        # <= M[s] & A[t]. At maximality the two ends are equal.
        if r != (M[M[r]] & A[A[r]]):
            continue
        for s in submasks(M[r]):
            t = A[r] & B[s]
            if s == M[r] & B[t] and r == M[s] & A[t]:
                yield r, s, t


def four_types(ms, trigger, cols):
    req = demands(ms, trigger, cols)
    for r, s, t in maximal_stars(ms):
        X, Y, Z = near(r), near(s), near(t)
        bits = [X[i] & Y[j] & Z[k] for i, j, k in cols]
        possible = union = 0
        for h, row in enumerate(bits):
            if row:
                possible |= 1 << h
                union |= row
        if union == 63 and all(possible & q for q in req):
            yield (r, s, t), bits


def check_four():
    records = load("four.json")
    need(len(records) == 2, "four records")
    proven = set()
    for rec in records:
        ms, trigger, g = tuple(rec["ms"]), tuple(rec["trigger"]), rec["g"]
        need((ms, trigger) == HARD[ms[0]], ms)
        cols = columns(ms)
        need(len(g) == 6 * len(cols) and all(type(v) is int for v in g), ms)
        for h in range(len(cols)):
            need(sum(g[6 * h : 6 * h + 6]) < 0, ms, h, "mean")
        local = {tuple(q[:3]): q[3:] for q in rec["q"]}
        need(len(local) == len(rec["q"]), ms, "duplicate state")
        terms = 0
        for star, rows in four_types(ms, trigger, cols):
            d = local.pop(star)
            need(
                len(d) == 24 and all(type(v) is int for v in d) and sum(d) >= 0,
                ms,
                star,
            )
            for h, bits in enumerate(rows):
                i, j, k = cols[h]
                for l in C:
                    if bits >> l & 1:
                        terms += 1
                        need(
                            d[i] + d[6 + j] + d[12 + k] + d[18 + l] <= g[6 * h + l],
                            ms,
                            star,
                            i,
                            j,
                            k,
                            l,
                        )
        need(not local, ms, "extra states")
        proven.add(ms)
        print(f"Four rows {ms}: {len(rec['q'])} maximal stars, {terms} inequalities.")
    need(proven == {ms for ms, _ in HARD.values()}, "four-row results")
    return proven

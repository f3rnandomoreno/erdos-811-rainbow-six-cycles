"""Reproduce the finite lemmas of 'Rainbow six-cycles' using integers only."""

from itertools import combinations

import four
import scores
import structure


def crossing_supports(pool):
    """Check that the only remaining unions of cross matchings are 656 and 920."""
    classes = scores.all_classes()
    cross = structure.A
    matching = [m for m in structure.FAMILY[656] if m & cross == m]
    scores.need(len(matching) == 6, "3 by 3 matchings")
    possible = set()
    for k in range(1, 7):
        for part in combinations(matching, k):
            union = 0
            for m in part:
                union |= m
            if classes[union] in pool:
                possible.add(classes[union])
    scores.need(possible == {656, 920}, "crossing supports", possible)


def verify():
    pool, covers = scores.first_stage()
    scores.need(set(structure.REPS) == pool, "interface to support tests")
    scores.need(
        structure.CLASSES
        == {m: q for m, q in scores.all_classes().items() if q in pool},
        "labelling",
    )
    four.isolate_five_cycle(pool, covers)
    blocked = four.check_four()
    scores.need((684, 1336, 2164) in blocked and (1880, 1112, 28715) in blocked)
    # Under the assumption of no global cut, these steps eliminate the
    # connected types and prove the two-palette test for 920.
    structure.structure()
    crossing_supports(pool - {4060, 2012, 1884, 1880})
    structure.incompatibility()
    scores.last_stage(pool - {684, 4060, 2012, 1884, 1880, 920})
    print("All finite checks passed.")


if __name__ == "__main__":
    verify()

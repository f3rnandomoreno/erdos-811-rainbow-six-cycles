"""Reject deliberately corrupted copies of the certificates in memory."""

from copy import deepcopy
from unittest.mock import patch

import four as f
import scores as s

initial = {r["m"]: r for r in s.load("initial1.json") + s.load("initial2.json")}
last = {r["m"]: r for r in s.load("last.json")}
stars = s.load("four.json")
trials = 0


def rejected(label, call, key):
    global trials
    try:
        call()
    except (ValueError, KeyError) as e:
        if key not in str(e):
            raise
        print("REJECT", label, type(e).__name__, str(e)[:165])
        trials += 1
    else:
        raise RuntimeError(("mutation accepted", label))


record = deepcopy(initial[684])
record["q"].pop()
rejected("omit pair", lambda: s.check_one(record), "coverage")
record = deepcopy(initial[684])
record["g"][0][1] += 100000
rejected("positive mean", lambda: s.check_one(record), "column mean")
record = deepcopy(initial[684])
record["q"][0][2] += 100000
rejected(
    "violated slack",
    lambda: s.check_one(record),
    str(tuple([684] + record["q"][0][:2]))[:-1],
)
record = deepcopy(initial[15])
record["g"].append([record["g"][0][0], record["g"][0][1] + 1])
rejected("conflicting orbit", lambda: s.check_one(record), "orbit")


def erase(r):
    r = deepcopy(r)
    r["g"] = []
    r["q"] = [row[:2] + [0] * 18 for row in r["q"]]
    return r


rejected(
    "erase first strict diagonal", lambda: s.check_one(erase(initial[4060])), "diagonal"
)
H = s.family((5905, 656))
rejected(
    "erase last strict diagonal", lambda: s.check_one(erase(last[656]), H), "diagonal"
)
rejected(
    "erase local strictness",
    lambda: s.check_one(erase(last[3]), H),
    "no strict inequality",
)
with patch.object(s, "bridge", return_value=False):
    rejected("ignore bridge", lambda: s.check_one(last[3], H), "coverage")
covers = s.check_one(initial[684])[1]
with patch.object(f, "viable", return_value=True):
    rejected(
        "omit doubly stochastic check",
        lambda: f.isolate_five_cycle(s.SHORT, covers),
        "C5 branch",
    )


def four_mutation(label, change, expected):
    records = deepcopy(stars)
    change(records[0])
    with patch.object(f, "load", return_value=records):
        rejected(label, f.check_four, expected)


four_mutation("missing star", lambda r: r["q"].pop(0), str(tuple(stars[0]["q"][0][:3])))
four_mutation("duplicated star", lambda r: r["q"].append(r["q"][0]), "duplicate state")
four_mutation("mean zero", lambda r: r["g"].__setitem__(slice(0, 6), [0] * 6), "mean")
four_mutation(
    "violated 4-row slack",
    lambda r: r["q"][0].__setitem__(3, 100000),
    str(tuple(stars[0]["q"][0][:3])),
)
print("Rejected controls", trials)

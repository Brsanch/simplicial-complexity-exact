"""Independent naive check of rigidity (no strong collapse, no C code).

For a facet set D of K x K: enumerate the full contiguity class of pi_1|D under
single-vertex moves (which generate contiguity classes exactly) and report whether
pi_2|D is in it.  Pure Python; for small D only.
Usage: python3 naive_bfs_check.py <complex> <learned json> [limit]
"""
import json
import sys
from itertools import combinations

FACETS = {
    "rp2": [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 1, 5),
            (1, 2, 4), (2, 3, 5), (3, 4, 1), (4, 5, 2), (5, 1, 3)],
    "torus": [(i, (i + 1) % 7, (i + 3) % 7) for i in range(7)] + [(i, (i + 2) % 7, (i + 3) % 7) for i in range(7)],
    "klein": [(0, 1, 2), (1, 2, 6), (0, 2, 4), (0, 4, 6), (0, 3, 6), (0, 1, 5), (1, 3, 5), (0, 5, 7),
              (0, 3, 7), (1, 3, 7), (2, 3, 5), (2, 3, 6), (2, 4, 5), (4, 5, 7), (1, 4, 7), (1, 4, 6)],
}


def product(kf):
    out = []
    for s in kf:
        for t in kf:
            for tsteps in combinations(range(4), 2):
                i = j = 0
                pts = [(s[0], t[0])]
                for st in range(4):
                    if st in tsteps:
                        j += 1
                    else:
                        i += 1
                    pts.append((s[i], t[j]))
                out.append(tuple(pts))
    return out


def component_contains(kf, sims, limit):
    faces = {frozenset(s) for f in kf for r in range(1, 4) for s in combinations(f, r)}
    nv = 1 + max(max(f) for f in kf)
    pts = sorted({x for s in sims for x in s})
    idx = {x: i for i, x in enumerate(pts)}
    inc = [[tuple(idx[y] for y in s) for s in sims if x in s] for x in pts]
    start = tuple(x[0] for x in pts)
    goal = tuple(x[1] for x in pts)
    seen = {start}
    stack = [start]
    while stack:
        st = stack.pop()
        if st == goal:
            return "DOMAIN", len(seen)
        for xi in range(len(pts)):
            for b in range(nv):
                if b == st[xi]:
                    continue
                if all(frozenset(st[y] for y in s) | {b} in faces for s in inc[xi]):
                    ns = st[:xi] + (b,) + st[xi + 1:]
                    if ns not in seen:
                        seen.add(ns)
                        stack.append(ns)
                        if len(seen) > limit:
                            return "UNKNOWN", len(seen)
    return "RIGID", len(seen)


if __name__ == "__main__":
    name = sys.argv[1]
    kf = [tuple(sorted(f)) for f in FACETS[name]]
    prod = product(kf)
    L = json.load(open(sys.argv[2]))
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 3_000_000
    for l in L:
        if l["verdict"] != "RIGID":
            continue
        sims = [prod[f] for f in l["facets"]]
        r = component_contains(kf, sims, limit)
        # also from pi_2 side
        sims_t = [tuple((b, a) for (a, b) in s) for s in sims]
        r2 = component_contains(kf, sims_t, limit)
        print(len(l["facets"]), l["facets"], "cells", sorted({(kf[f // (6 * len(kf))], kf[(f // 6) % len(kf)]) for f in l["facets"]}), "pi1-class:", r, "pi2-class:", r2)

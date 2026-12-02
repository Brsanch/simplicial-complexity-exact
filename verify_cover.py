"""Independent checker for a cover certificate (shares no code with cegar.py).

Rebuilds K x K from the facet list, validates external/filename parameters (name, k)
against the certificate payload, and checks: classes cover every facet; each chain
starts at pi_1 and ends at pi_2 on the class's grid points; every map is simplicial
and consecutive maps are contiguous on every facet of the class.
Usage: python3 verify_cover.py results/cover_<name>_k<k>.json [expected_name] [expected_k]
"""
import json
import os
import re
import sys
from itertools import combinations

FACETS = {
    "rp2": [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 1, 5),
            (1, 2, 4), (2, 3, 5), (3, 4, 1), (4, 5, 2), (5, 1, 3)],
    "torus": [(i, (i + 1) % 7, (i + 3) % 7) for i in range(7)] + [(i, (i + 2) % 7, (i + 3) % 7) for i in range(7)],
    "klein": [(0, 1, 2), (1, 2, 6), (0, 2, 4), (0, 4, 6), (0, 3, 6), (0, 1, 5), (1, 3, 5), (0, 5, 7),
              (0, 3, 7), (1, 3, 7), (2, 3, 5), (2, 3, 6), (2, 4, 5), (4, 5, 7), (1, 4, 7), (1, 4, 6)],
    "mobius": [(i, (i + 1) % 5, (i + 2) % 5) for i in range(5)],
}


def _strict_int(val, label):
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"non-integer {label}: {val!r}")
    return val


def main(path, expected_name=None, expected_k=None):
    base = os.path.basename(path)
    m = re.match(r"^cover_([a-z0-9]+)_k(\d+)\.json$", base)
    if m:
        fn_name, fn_k = m.group(1), int(m.group(2))
        if expected_name is None:
            expected_name = fn_name
        elif expected_name != fn_name:
            raise ValueError(f"CLI expected_name={expected_name!r} disagrees with filename {base!r}")
        if expected_k is None:
            expected_k = fn_k
        elif expected_k != fn_k:
            raise ValueError(f"CLI expected_k={expected_k} disagrees with filename {base!r}")

    with open(path) as fh:
        c = json.load(fh)

    if not isinstance(c, dict) or "name" not in c or "k" not in c or "classes" not in c or "chains" not in c:
        raise ValueError("missing required certificate keys (name, k, classes, chains)")
    cname = c["name"]
    if cname not in FACETS:
        raise ValueError(f"unknown complex {cname!r}")
    ck = _strict_int(c["k"], "k")
    if ck < 1:
        raise ValueError(f"invalid k={ck}")
    if expected_name is not None and cname != expected_name:
        raise ValueError(f"certificate name {cname!r} != expected {expected_name!r}")
    if expected_k is not None and ck != expected_k:
        raise ValueError(f"certificate k={ck} != expected {expected_k}")
    if len(c["classes"]) != len(c["chains"]) or len(c["classes"]) > ck:
        raise ValueError("classes/chains length mismatch or exceeds k")

    kf = [tuple(sorted(f)) for f in FACETS[cname]]
    n = 1 + max(max(f) for f in kf)
    faces = {frozenset(s) for f in kf for r in range(1, 4) for s in combinations(f, r)}
    prod = []
    for s in kf:
        for t in kf:
            for path_ in combinations(range(4), 2):
                i = j = 0
                pts = [(s[0], t[0])]
                for st in range(4):
                    if st in path_:
                        j += 1
                    else:
                        i += 1
                    pts.append((s[i], t[j]))
                prod.append(pts)
    assert len(prod) == 6 * len(kf) ** 2
    covered = set()
    for cls, ch in zip(c["classes"], c["chains"]):
        if not cls:
            continue
        if not isinstance(ch, list) or len(ch) < 1:
            raise ValueError("non-empty class has empty chain")
        maps = []
        for mp in ch:
            parsed = {}
            for p, v in mp.items():
                pi = int(p)
                vi = _strict_int(v, "vertex image")
                if not (0 <= pi < n * n) or not (0 <= vi < n):
                    raise ValueError(f"out-of-range map entry {p!r}: {v!r}")
                parsed[(pi // n, pi % n)] = vi
            maps.append(parsed)
        for f in cls:
            fi = _strict_int(f, "facet index")
            if not (0 <= fi < len(prod)):
                raise ValueError(f"out-of-range facet index {fi}")
            sig = prod[fi]
            for (a, b) in sig:
                for mp in maps:
                    if (a, b) not in mp:
                        raise ValueError(f"missing grid point {(a, b)} in chain map")
                if maps[0][(a, b)] != a or maps[-1][(a, b)] != b:
                    raise ValueError("endpoints do not match projections")
            for i, mp in enumerate(maps):
                if frozenset(mp[x] for x in sig) not in faces:
                    raise ValueError("intermediate map not simplicial")
                if i + 1 < len(maps):
                    u = {mp[x] for x in sig} | {maps[i + 1][x] for x in sig}
                    if frozenset(u) not in faces:
                        raise ValueError("consecutive maps not contiguous")
            covered.add(fi)
    if covered != set(range(len(prod))):
        raise ValueError(f"uncovered facets: {len(prod) - len(covered)}")
    used = sum(1 for x in c["classes"] if x)
    print(f"OK: {cname} K x K ({len(prod)} facets) covered by {used} domains;"
          f" chain links {[len(ch) - 1 for ch in c['chains'] if ch]}; SC_strict <= {used - 1}")


if __name__ == "__main__":
    exp_name = sys.argv[2] if len(sys.argv) > 2 else None
    exp_k = int(sys.argv[3]) if len(sys.argv) > 3 else None
    main(sys.argv[1], expected_name=exp_name, expected_k=exp_k)

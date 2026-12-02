"""Integral winding: Z-valued 1-cocycles of K (oriented by vertex order).

Lemma 'contiguity preserves winding' holds verbatim over Z (abelian group), so a
facet class D is a domain only if c = pr1*u - pr2*u is a Z-coboundary on D's 1-skeleton
for each integral cocycle u. Uses exact rational RREF from the Python standard library.
"""
from fractions import Fraction
from itertools import combinations
import math

from sc import Complex, Product, COMPLEXES


def _rref_q(rows, ncols):
    mat = [[Fraction(x) for x in r] for r in rows]
    pivs = []
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(mat)) if mat[i][c] != 0), None)
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        scale = mat[r][c]
        mat[r] = [v / scale for v in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(ncols)]
        pivs.append(c)
        r += 1
        if r == len(mat):
            break
    return mat[:r], pivs


def z_cocycles(K):
    """Return a Z-linearly independent basis of integral 1-cocycles modulo coboundaries."""
    E = K.edges
    ei = {e: i for i, e in enumerate(E)}
    m = len(E)
    rows = []
    for a, b, c in K.facets:
        row = [0] * m
        row[ei[(a, b)]] += 1
        row[ei[(b, c)]] += 1
        row[ei[(a, c)]] -= 1
        rows.append(row)
    R, pivs = _rref_q(rows, m)
    free = [c for c in range(m) if c not in pivs]
    null_vecs = []
    for f in free:
        vec = [Fraction(0)] * m
        vec[f] = Fraction(1)
        for pr, pc in zip(R, pivs):
            vec[pc] = -pr[f]
        lcm_den = 1
        for x in vec:
            lcm_den = math.lcm(lcm_den, x.denominator)
        null_vecs.append([int(x * lcm_den) for x in vec])

    cob_rows = []
    for v in range(K.n):
        row = [0] * m
        for a, b in E:
            if a == v:
                row[ei[(a, b)]] -= 1
            if b == v:
                row[ei[(a, b)]] += 1
        cob_rows.append(row)
    cur_r, cur_pivs = _rref_q(cob_rows, m)
    cur_rank = len(cur_pivs)
    out = []
    for z in null_vecs:
        nr, npivs = _rref_q(cur_r + [z], m)
        if len(npivs) > cur_rank:
            cur_r, cur_rank = nr, len(npivs)
            out.append({E[i]: z[i] for i in range(m)})
    return out


def uz(u, a, b):
    if a == b:
        return 0
    return u[(a, b)] if a < b else -u[(b, a)]


def mismatch_cycles(P, fids, us):
    """Return (u, edge, discrepancy) on <fids>'s 1-skeleton where pr1, pr2 windings differ, or None."""
    edges = {tuple(sorted(e)) for f in fids for e in combinations(P.facets[f], 2)}
    adj = {}
    for a, b in edges:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    for u in us:
        pot = {}

        def c(a, b):
            return uz(u, P.p1(a), P.p1(b)) - uz(u, P.p2(a), P.p2(b))

        for s in adj:
            if s in pot:
                continue
            pot[s] = 0
            st = [s]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in pot:
                        pot[y] = pot[x] + c(x, y)
                        st.append(y)
                    elif pot[y] != pot[x] + c(x, y):
                        return u, (x, y), pot[x] + c(x, y) - pot[y]
    return None


if __name__ == "__main__":
    import json
    import sys

    name = sys.argv[1]
    in_path = sys.argv[2] if len(sys.argv) > 2 else f"results/learned_rigid_{name}.json"
    K = Complex(COMPLEXES[name])
    P = Product(K)
    us = z_cocycles(K)
    print(name, "H^1(Z) rank", len(us))
    with open(in_path, encoding="utf-8") as fh:
        records = json.load(fh)
    for l in records:
        if l["verdict"] == "RIGID":
            print(len(l["facets"]), "Z-winding mismatch:", mismatch_cycles(P, l["facets"], us) is not None)

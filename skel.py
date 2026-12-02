"""Skeleton-level contiguity decision via 2-flag completion Flag_2(S) and symmetry checks.

When every minimal non-face of K has cardinality at most 3 (which holds for every
connected 2-manifold triangulation other than the boundary of a 3-simplex), a vertex
map phi: V(D) -> V(K) is simplicial on a subcomplex D <= K x K if and only if it is
simplicial on the 2-skeleton D^(2), and two maps are contiguous on D if and only if
they are contiguous on D^(2). Completing a subcomplex S of dimension <= 2 to its
2-flag complex Flag_2(S) restores higher cliques without altering Simp(S, K) or its
contiguity relation, enabling Barmak-Minian strong collapse before BFS.
"""
from itertools import combinations, permutations

import exact


def flag2_maximal(tris, edges=(), verts=()):
    """Return the maximal simplices (sorted vertex tuples) of Flag_2(S), where S has
    triangles `tris` (3-tuples), additional edges `edges` (2-tuples), and optional
    isolated 0-simplices `verts` (integers).
    Uses exact upward level-by-level bitmask intersection."""
    tri_list = [tuple(sorted(t)) for t in {tuple(sorted(t)) for t in tris}]
    edge_set = {tuple(sorted(e)) for e in edges}
    for a, b, c in tri_list:
        edge_set.add((a, b))
        edge_set.add((a, c))
        edge_set.add((b, c))
    vert_set = set(verts) | {x for e in edge_set for x in e}
    if not vert_set:
        return []
    if not edge_set:
        return [(v,) for v in sorted(vert_set)]
    non_iso = {x for e in edge_set for x in e}
    iso_max = [(v,) for v in sorted(vert_set - non_iso)]

    ord_verts = sorted(non_iso)
    idx = {v: i for i, v in enumerate(ord_verts)}
    m = len(ord_verts)
    tri_mask = [[0] * m for _ in range(m)]
    L3 = []
    for a, b, c in tri_list:
        ia, ib, ic = idx[a], idx[b], idx[c]
        tri_mask[ia][ib] |= 1 << ic
        tri_mask[ia][ic] |= 1 << ib
        tri_mask[ib][ic] |= 1 << ia
        L3.append((ia, ib, ic))

    max_sims = list(iso_max)
    for a, b in sorted(edge_set):
        ia, ib = idx[a], idx[b]
        if tri_mask[ia][ib] == 0:
            max_sims.append((a, b))

    cur_level = sorted(set(L3))
    all_ones = (1 << m) - 1
    while cur_level:
        next_level = []
        for c in cur_level:
            c_mask = 0
            for u in c:
                c_mask |= 1 << u
            common = all_ones & ~c_mask
            for i in range(len(c)):
                u = c[i]
                for j in range(i + 1, len(c)):
                    common &= tri_mask[u][c[j]]
                    if not common:
                        break
                if not common:
                    break
            if common == 0:
                max_sims.append(tuple(ord_verts[u] for u in c))
            else:
                hi = common >> (c[-1] + 1)
                w = c[-1] + 1
                while hi:
                    tz = (hi & -hi).bit_length() - 1
                    next_level.append(c + (w + tz,))
                    hi &= hi - 1
        cur_level = next_level
    return sorted(max_sims)


def decide_skel(P, tris, edges=(), verts=(), limit=400_000):
    """Exact contiguity decision for a subcomplex S = (tris, edges, verts) <= K x K."""
    assert all(len(N) <= 3 for N in P.K.minnon), "2-flag reduction requires minimal non-faces of size <= 3"
    max_s = flag2_maximal(tris, edges, verts)
    if not max_s:
        return "DOMAIN", []
    return exact.decide(P, max_s, limit=limit)


def swap_pt(n, x):
    """Factor-swap involution (a, b) -> (b, a) on grid point a*n + b."""
    return (x % n) * n + (x // n)


def swap_simp(n, s):
    """Factor-swap involution on a simplex tuple of grid points."""
    return tuple(sorted(swap_pt(n, x) for x in s))


def complex_automorphisms(K):
    """Return all simplicial automorphisms of K (for small n <= 8) as vertex tuples."""
    kf_set = set(K.facets)
    out = []
    for p in permutations(range(K.n)):
        ok = True
        for f in K.facets:
            if tuple(sorted(p[v] for v in f)) not in kf_set:
                ok = False
                break
        if ok:
            out.append(p)
    return out


def factor_preserving_product_automorphisms(P):
    """Enumerate all factor-permuting maps (alpha x beta) and tau o (alpha x beta)
    with alpha, beta in Aut(K), returning those that preserve the staircase
    triangulation P = K x K."""
    K = P.K
    n = K.n
    auts = complex_automorphisms(K)
    pf_set = set(P.facets)
    preserved = []
    for a in auts:
        for b in auts:
            ok_id = True
            for f in P.facets:
                if tuple(sorted(a[x // n] * n + b[x % n] for x in f)) not in pf_set:
                    ok_id = False
                    break
            if ok_id:
                preserved.append(("id", a, b))
            ok_sw = True
            for f in P.facets:
                if tuple(sorted(b[x % n] * n + a[x // n] for x in f)) not in pf_set:
                    ok_sw = False
                    break
            if ok_sw:
                preserved.append(("swap", a, b))
    return auts, preserved

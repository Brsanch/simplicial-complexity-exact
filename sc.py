"""Core objects for strict simplicial complexity at subdivision level 0.

K: pure 2-dim complex on ordered vertices 0..n-1 (facet lists copied from
arXiv:2611.33804's source repo, opti/src/gpu_sc.py, tag arxiv-v1).
K x K: ordered (staircase) product; facets = monotone lattice paths in s x t.
"""
from itertools import combinations, product

COMPLEXES = {
    "rp2": [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 1, 5),
            (1, 2, 4), (2, 3, 5), (3, 4, 1), (4, 5, 2), (5, 1, 3)],
    "torus": [tuple(sorted((i, (i + 1) % 7, (i + 3) % 7))) for i in range(7)]
           + [tuple(sorted((i, (i + 2) % 7, (i + 3) % 7))) for i in range(7)],
    "klein": [(0, 1, 2), (1, 2, 6), (0, 2, 4), (0, 4, 6), (0, 3, 6), (0, 1, 5),
              (1, 3, 5), (0, 5, 7), (0, 3, 7), (1, 3, 7), (2, 3, 5), (2, 3, 6),
              (2, 4, 5), (4, 5, 7), (1, 4, 7), (1, 4, 6)],
    "mobius": [tuple(sorted((i, (i + 1) % 5, (i + 2) % 5))) for i in range(5)],
}


class Complex:
    def __init__(self, facets):
        self.facets = [tuple(sorted(f)) for f in facets]
        self.n = 1 + max(max(f) for f in self.facets)
        self.faces = set()
        for f in self.facets:
            for r in range(1, len(f) + 1):
                for c in combinations(f, r):
                    self.faces.add(frozenset(c))
        # minimal non-faces
        self.minnon = []
        for r in range(2, max(len(f) for f in self.facets) + 2):
            for c in combinations(range(self.n), r):
                fc = frozenset(c)
                if fc in self.faces:
                    continue
                if all(frozenset(d) in self.faces for d in combinations(c, r - 1)):
                    self.minnon.append(c)
        self.edges = sorted(tuple(sorted(e)) for e in self.faces if len(e) == 2)

    def is_face(self, s):
        return frozenset(s) in self.faces


class Product:
    def __init__(self, K):
        self.K = K
        n = K.n
        self.cells = []
        self.facets = []  # tuples of grid points (a,b) encoded a*n+b
        self.cell_of = []
        for si, s in enumerate(K.facets):
            for ti, t in enumerate(K.facets):
                p, q = len(s) - 1, len(t) - 1
                for steps in combinations(range(p + q), q):
                    i = j = 0
                    path = [s[0] * n + t[0]]
                    for k in range(p + q):
                        if k in steps:
                            j += 1
                        else:
                            i += 1
                        path.append(s[i] * n + t[j])
                    self.facets.append(tuple(path))
                    self.cell_of.append((si, ti))
        self.nf = len(self.facets)
        self.pts = sorted({x for f in self.facets for x in f})
        self.edges = sorted({tuple(sorted(e)) for f in self.facets for e in combinations(f, 2)})

    def p1(self, x):
        return x // self.K.n

    def p2(self, x):
        return x % self.K.n


def z2_cocycle(K):
    """A Z2 1-cocycle u representing a generator set of H^1(K;Z2) - returns list of
    cocycles (dict edge->bit) forming a basis of H^1(K;Z2)."""
    E = K.edges
    eidx = {e: i for i, e in enumerate(E)}
    tris = [f for f in K.facets if len(f) == 3]
    # cocycles: u with delta u = 0 on triangles. coboundaries: delta of vertex fns.
    # Solve over GF(2) by brute linear algebra.
    m = len(E)
    rows = []
    for t in tris:
        r = [0] * m
        for e in combinations(t, 2):
            r[eidx[e]] = 1
        rows.append(r)
    Z = nullspace_gf2(rows, m)
    B = []
    for v in range(K.n):
        r = [0] * m
        for e in E:
            if v in e:
                r[eidx[e]] = 1
        B.append(r)
    # pick cocycles independent mod coboundaries
    basis = rank_gf2(B)
    out = []
    cur = [list(b) for b in basis]
    for z in Z:
        if rank_after(cur, z) > len(cur):
            cur.append(z)
            out.append({E[i]: z[i] for i in range(m)})
            cur = [list(b) for b in rank_gf2(cur)]
    return out


def _reduce(rows):
    rows = [r[:] for r in rows]
    piv = []
    R = []
    for r in rows:
        for (pc, pr) in zip(piv, R):
            if r[pc]:
                r = [a ^ b for a, b in zip(r, pr)]
        if any(r):
            pc = r.index(1)
            # eliminate pc from existing
            R2 = []
            for pr in R:
                if pr[pc]:
                    pr = [a ^ b for a, b in zip(pr, r)]
                R2.append(pr)
            R = R2 + [r]
            piv = piv + [pc]
    return R, piv


def rank_gf2(rows):
    R, _ = _reduce(rows)
    return R


def rank_after(rows, z):
    return len(rank_gf2(rows + [z]))


def nullspace_gf2(rows, m):
    R, piv = _reduce(rows)
    free = [c for c in range(m) if c not in piv]
    out = []
    for f in free:
        x = [0] * m
        x[f] = 1
        for pr, pc in zip(R, piv):
            if pr[f]:
                x[pc] = 1
        out.append(x)
    return out


def u_of(u, a, b):
    if a == b:
        return 0
    return u[(min(a, b), max(a, b))]


def nondecreasing_simplicial_maps(K):
    """All non-decreasing simplicial w: V->V, w != id."""
    n = K.n
    out = []

    def rec(v, prev, w):
        if v == n:
            if tuple(w) != tuple(range(n)) and all(K.is_face({w[x] for x in f}) for f in K.facets):
                out.append(tuple(w))
            return
        for c in range(prev, n):
            w.append(c)
            # prune: check facets fully assigned
            ok = True
            for f in K.facets:
                if f[-1] == v and not K.is_face({w[x] for x in f}):
                    ok = False
                    break
            if ok:
                rec(v + 1, c, w)
            w.pop()

    rec(0, 0, [])
    return out


def graph_facet_sets(P, w, transpose=False):
    """Facets-free description: Gamma_w as a set of product simplices (tuples of grid pts),
    returned as list of its facets (images of K's facets)."""
    n = P.K.n
    sims = []
    for f in P.K.facets:
        if transpose:
            pts = sorted(w[v] * n + v for v in f)
        else:
            pts = sorted(v * n + w[v] for v in f)
        sims.append(tuple(pts))
    return sims


if __name__ == "__main__":
    for name in ["mobius", "rp2", "torus", "klein"]:
        K = Complex(COMPLEXES[name])
        P = Product(K)
        ws = nondecreasing_simplicial_maps(K)
        print(name, "V", K.n, "F", len(K.facets), "KxK facets", P.nf, "pts", len(P.pts),
              "edges", len(P.edges), "minnon", len(K.minnon), "H1 basis", len(z2_cocycle(K)),
              "graphs", len(ws), "graphs+T", 2 * len(ws))

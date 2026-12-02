"""Python wrapper for ccbfs: exact (chain-length-free) domain decision."""
import os
import subprocess

from sc import Complex, Product, COMPLEXES

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "ccbfs")


def build():
    src = os.path.join(HERE, "ccbfs.c")
    if not os.path.exists(BIN) or os.path.getmtime(BIN) < os.path.getmtime(src):
        subprocess.check_call(["cc", "-O3", "-o", BIN, src])


def maximal(sims):
    sims = sorted({frozenset(s) for s in sims}, key=len, reverse=True)
    out = []
    for s in sims:
        if not any(s <= t for t in out):
            out.append(s)
    return out


def strong_collapse(sims):
    """Remove dominated vertices one at a time (Barmak-Minian strong collapse).
    If x is dominated by x' in D, the retraction r: D -> D - x (x -> x') has
    i r ~ id_D, so f ~ (f|_{D-x}) r for every f: D -> K and restriction is a
    bijection on contiguity classes; hence pr1 ~ pr2 on D iff on D - x."""
    M = maximal(sims)
    changed = True
    while changed:
        changed = False
        verts = sorted({x for s in M for x in s})
        if len(verts) <= 1:
            break
        for x in verts:
            star = [s for s in M if x in s]
            common = frozenset.intersection(*star) - {x}
            if common:
                M = maximal([s - {x} if x in s else s for s in M if (s - {x})] )
                changed = True
                break
    return [tuple(sorted(s)) for s in M]


def decide(P, simplices, limit=2_000_000, collapse=True):
    """simplices: iterable of tuples of grid points (encoded a*n+b). Returns (verdict, info)."""
    build()
    K = P.K
    n = K.n
    if collapse:
        simplices = strong_collapse(simplices)
    pts = sorted({x for s in simplices for x in s})
    if len(pts) > 42:
        return "UNKNOWN", ["toomanypoints", str(len(pts))]
    loc = {x: i for i, x in enumerate(pts)}
    isf = [0] * (1 << n)
    for m in range(1 << n):
        vs = [v for v in range(n) if m >> v & 1]
        isf[m] = 1 if (not vs or K.is_face(vs)) else 0
    lines = [str(n), str(1 << n), " ".join(map(str, isf)), str(len(pts))]
    lines += [f"{x // n} {x % n}" for x in pts]
    sims = sorted(set(tuple(s) for s in simplices))
    lines.append(str(len(sims)))
    lines += [f"{len(s)} " + " ".join(str(loc[x]) for x in s) for s in sims]
    lines.append(str(limit))
    out = subprocess.run([BIN], input="\n".join(lines), capture_output=True, text=True, check=True).stdout.split()
    return out[0], out[1:]


def rect(P, v, w):
    K = P.K
    return [P.facets[i] for i in range(P.nf)
            if v in K.facets[P.cell_of[i][0]] and w in K.facets[P.cell_of[i][1]]]


if __name__ == "__main__":
    from sc import nondecreasing_simplicial_maps, graph_facet_sets
    for name in ["mobius", "rp2"]:
        K = Complex(COMPLEXES[name]); P = Product(K)
        print(name, "rect(0,0):", decide(P, rect(P, 0, 0)))
        print(name, "rect(0,1):", decide(P, rect(P, 0, 1)))
        ws = nondecreasing_simplicial_maps(K)
        res = {}
        for w in ws[:40]:
            r = decide(P, graph_facet_sets(P, w))[0]
            res[r] = res.get(r, 0) + 1
        print(name, "first 40 graphs:", res)
        print(name, "single facet:", decide(P, [P.facets[0]]), "whole KxK:", decide(P, P.facets, limit=200000))


def strong_collapse_steps(sims):
    """Like strong_collapse, also returns the list of (x, x') removals in order."""
    M = maximal(sims)
    steps = []
    while True:
        verts = sorted({x for s in M for x in s})
        if len(verts) <= 1:
            break
        hit = False
        for x in verts:
            star = [s for s in M if x in s]
            common = frozenset.intersection(*star) - {x}
            if common:
                steps.append((x, min(common)))
                M = maximal([s - {x} if x in s else s for s in M if (s - {x})])
                hit = True
                break
        if not hit:
            break
    return [tuple(sorted(s)) for s in M], steps


def decide_chain(P, fids, limit=2_000_000):
    """Exact decision for the facet-generated subcomplex <fids>.
    Returns ('DOMAIN', maps) with an explicit chain on all grid points of <fids>,
    ('RIGID', info) or ('UNKNOWN', info)."""
    build()
    K = P.K; n = K.n
    full_pts = sorted({x for f in fids for x in P.facets[f]})
    core, steps = strong_collapse_steps([P.facets[f] for f in fids])
    pts = sorted({x for s in core for x in s})
    if len(pts) > 42:
        return "UNKNOWN", ["toomanypoints", len(pts)]
    loc = {x: i for i, x in enumerate(pts)}
    isf = [1 if (not [v for v in range(n) if m >> v & 1] or K.is_face([v for v in range(n) if m >> v & 1])) else 0
           for m in range(1 << n)]
    lines = [str(n), str(1 << n), " ".join(map(str, isf)), str(len(pts))]
    lines += [f"{x // n} {x % n}" for x in pts]
    lines.append(str(len(core)))
    lines += [f"{len(s)} " + " ".join(str(loc[x]) for x in s) for s in core]
    lines += [str(limit), "1"]
    out = subprocess.run([BIN], input="\n".join(lines), capture_output=True, text=True, check=True).stdout.split("\n")
    head = out[0].split()
    if head[0] != "DOMAIN":
        return head[0], head[1:]
    if len(out) > 1 and out[1].startswith("PATH"):
        L = int(out[1].split()[1])
        states = [[int(c) for c in out[2 + i]] for i in range(L)]
    else:
        states = [[x // n for x in pts]]
    # composite retractions R_j as maps on full_pts
    R = {x: x for x in full_pts}
    Rs = [dict(R)]
    for (x, xp) in steps:
        R = {y: (xp if R[y] == x else R[y]) for y in full_pts}
        Rs.append(dict(R))
    maps = []
    for Rj in Rs:  # pr1 o R_j
        maps.append({y: Rj[y] // n for y in full_pts})
    for stt in states:
        maps.append({y: stt[loc[R[y]]] for y in full_pts})
    for Rj in reversed(Rs):  # pr2 o R_j
        maps.append({y: Rj[y] % n for y in full_pts})
    out_maps = [maps[0]]
    for mp in maps[1:]:
        if mp != out_maps[-1]:
            out_maps.append(mp)
    return "DOMAIN", out_maps

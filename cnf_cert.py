"""DIMACS CNF for 'K x K has a cover by k contiguity domains' relaxed by proven
necessary conditions, for a DRAT certificate of unsatisfiability.

Variables: x[f][j] (facet f in class j), p[e][j] (simplex e present in class j),
q[u][x][j] (Z2 potential of grid point x for cocycle u in class j).
Clauses (each a consequence of "class j is a domain", so UNSAT => no k-cover):
  * every facet in at least one class (classes may overlap; overlap only weakens);
  * x[f][j] -> p[e][j] for each edge/triangle e of f;
  * p[e][j] -> q[u][a][j] xor q[u][b][j] = u(pr1 e) + u(pr2 e)   (Z2 winding, every walk length);
  * not all p[z][j] for the triangles z of each rigid graph Gamma_w, Gamma_w^T;
  * not all x[f][j] for f in each exactly-rigid learned set;
  * x[0][0] (classes are interchangeable).
Usage: python cnf_cert.py <complex> <k> <rigid_sets.json> out.cnf
"""
import json
import sys
from itertools import combinations

from sc import Complex, Product, COMPLEXES, z2_cocycle, u_of, nondecreasing_simplicial_maps, graph_facet_sets


def build(name, k, sets):
    K = Complex(COMPLEXES[name]); P = Product(K)
    nv = [0]

    def new():
        nv[0] += 1
        return nv[0]

    x = [[new() for _ in range(k)] for _ in range(P.nf)]
    cl = []
    for f in range(P.nf):
        cl.append(x[f][:])
    p = {}

    def pres(e, j):
        if (e, j) not in p:
            p[e, j] = new()
        return p[e, j]

    for f, sig in enumerate(P.facets):
        for r in (2, 3):
            for e in combinations(sig, r):
                for j in range(k):
                    cl.append([-x[f][j], pres(e, j)])
    for u in z2_cocycle(K):
        for j in range(k):
            q = {pt: new() for pt in P.pts}
            for (a, b) in P.edges:
                c = u_of(u, P.p1(a), P.p1(b)) ^ u_of(u, P.p2(a), P.p2(b))
                pe = pres((a, b), j)
                if c == 0:
                    cl += [[-pe, -q[a], q[b]], [-pe, q[a], -q[b]]]
                else:
                    cl += [[-pe, q[a], q[b]], [-pe, -q[a], -q[b]]]
    ng = 0
    for w in nondecreasing_simplicial_maps(K):
        for T in (False, True):
            tris = graph_facet_sets(P, w, T)
            for j in range(k):
                cl.append([-pres(tuple(t), j) for t in tris])
            ng += 1
    for s in sets:
        for j in range(k):
            cl.append([-x[f][j] for f in s])
    cl.append([x[0][0]])
    return nv[0], cl, ng


if __name__ == "__main__":
    name, k, path, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    sets = [l["facets"] for l in json.load(open(path)) if l.get("verdict", "RIGID") == "RIGID"]
    n, cl, ng = build(name, k, sets)
    with open(out, "w") as fh:
        fh.write(f"c {name} k={k} graphs={ng} rigid_sets={len(sets)}\np cnf {n} {len(cl)}\n")
        for c in cl:
            fh.write(" ".join(map(str, c)) + " 0\n")
    print(f"wrote {out}: {n} vars, {len(cl)} clauses, graphs {ng}, sets {len(sets)}")

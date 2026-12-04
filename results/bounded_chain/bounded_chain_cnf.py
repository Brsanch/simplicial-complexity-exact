#!/usr/bin/env python3
"""CNF encoding of "the generated subcomplex D = overline{fids} of K x K admits a
contiguity chain of length <= L from pi_1|_D to pi_2|_D" (multi-vertex contiguity ~_1,
the paper's dist_D).

Variables (layers t = 0..L are the maps phi_t; there are L links between them):
  y[t][x][a]  phi_t sends vertex x of D to a in V(K)          (exactly one a per (t,x))
  u[t][s][v]  v in phi_t(s) for a face s of D with |s| <= 3  <=> OR_{x in s} y[t][x][v]
  z[t][s][v]  v in phi_t(s) u phi_{t+1}(s)                    <=> u[t][s][v] or u[t+1][s][v]
Clauses:
  exactly-one image for every (t, x);
  phi_0 = pi_1|_D and phi_L = pi_2|_D;
  every phi_t is simplicial: for every 2-skeleton face s and minimal non-face N of K,
      not all u[t][s][v], v in N;
  consecutive maps are contiguous: for every 2-skeleton face s and minimal non-face N,
      not all z[t][s][v], v in N.
Only faces of D of size <= 3 are constrained. This is exact (not a relaxation) when every
minimal non-face of K has size <= 3: a set of vertices of K is a simplex iff all its subsets
of size <= 3 are simplices, and likewise phi_t(sigma) u phi_{t+1}(sigma) for |sigma| > 3 is a
simplex iff this holds for all 3-subsets (Proposition prop:flag2 of the paper). The encoder
asserts the hypothesis on K.

UNSAT  => dist_D(pi_1|_D, pi_2|_D) > L.
SAT    => dist_D(pi_1|_D, pi_2|_D) <= L; check_chain_model.py re-verifies the decoded chain
          directly from the definitions.

Usage: python3 bounded_chain_cnf.py <torus|rp2> <L> <out.cnf> <f1,f2,...>
"""
import os
import sys
import itertools

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import sc  # noqa: E402


def build(name, fids, L):
    K = sc.Complex(sc.COMPLEXES[name])
    P = sc.Product(K)
    n = K.n
    assert all(len(N) <= 3 for N in K.minnon), "encoding needs minimal non-faces of size <= 3"
    sims = [P.facets[f] for f in fids]
    verts = sorted({x for s in sims for x in s})
    idx = {v: i for i, v in enumerate(verts)}
    faces = set()
    for s in sims:
        for r in (1, 2, 3):
            for c in itertools.combinations(s, r):
                faces.add(tuple(sorted(idx[x] for x in c)))
    faces = sorted(faces)
    nv = [0]

    def new():
        nv[0] += 1
        return nv[0]

    y = {(t, x, a): new() for t in range(L + 1) for x in range(len(verts)) for a in range(n)}
    u = {(t, si, v): new() for t in range(L + 1) for si in range(len(faces)) for v in range(n)}
    z = {(t, si, v): new() for t in range(L) for si in range(len(faces)) for v in range(n)}
    cl = []
    for t in range(L + 1):
        for x in range(len(verts)):
            cl.append([y[t, x, a] for a in range(n)])
            for a, b in itertools.combinations(range(n), 2):
                cl.append([-y[t, x, a], -y[t, x, b]])
    for x, v in enumerate(verts):
        cl.append([y[0, x, v // n]])   # phi_0 = pi_1
        cl.append([y[L, x, v % n]])    # phi_L = pi_2
    for t in range(L + 1):
        for si, s in enumerate(faces):
            for v in range(n):
                srcs = [y[t, x, v] for x in s]
                for q in srcs:
                    cl.append([-q, u[t, si, v]])
                cl.append([-u[t, si, v]] + srcs)
            for N in K.minnon:
                cl.append([-u[t, si, v] for v in N])
    for t in range(L):
        for si, s in enumerate(faces):
            for v in range(n):
                a, b, c = u[t, si, v], u[t + 1, si, v], z[t, si, v]
                cl.append([-a, c])
                cl.append([-b, c])
                cl.append([-c, a, b])
            for N in K.minnon:
                cl.append([-z[t, si, v] for v in N])
    return nv[0], cl, len(verts), len(faces)


def main():
    name, L, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    fids = [int(x) for x in sys.argv[4].split(",")]
    n, cl, npts, nfaces = build(name, fids, L)
    with open(out, "w") as fh:
        fh.write(f"c bounded-chain {name} L={L} fids={fids} D_vertices={npts} 2skel_faces={nfaces}\n")
        fh.write(f"p cnf {n} {len(cl)}\n")
        for c in cl:
            fh.write(" ".join(map(str, c)) + " 0\n")
    print(f"wrote {out}: vars {n} clauses {len(cl)} D verts {npts} faces {nfaces}")


if __name__ == "__main__":
    main()

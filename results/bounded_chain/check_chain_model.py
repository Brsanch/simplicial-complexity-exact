#!/usr/bin/env python3
"""Check a SAT model of a bounded-chain CNF (bounded_chain_cnf.py) directly from the
definitions, independently of the auxiliary u/z variables of the encoding.

Decodes phi_0, ..., phi_L from the y-variables (recomputing their numbering exactly as the
encoder assigns it) and verifies, over ALL faces of the generated subcomplex
D = overline{fids} (every dimension, not only the two-skeleton):
  * each phi_t is a well-defined vertex map and is simplicial D -> K;
  * phi_t and phi_{t+1} are contiguous for every t;
  * phi_0 = pi_1|_D and phi_L = pi_2|_D.
Exit code 0 and "OK" iff the model is a genuine contiguity chain of length L on D.

Usage: python3 check_chain_model.py <torus|rp2> <L> <f1,f2,...> <solver_output>
"""
import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import sc  # noqa: E402


def main():
    name, L = sys.argv[1], int(sys.argv[2])
    fids = [int(x) for x in sys.argv[3].split(",")]
    sol = sys.argv[4]
    K = sc.Complex(sc.COMPLEXES[name])
    P = sc.Product(K)
    n = K.n
    val = set()
    status = None
    for line in open(sol):
        if line.startswith("s "):
            status = line.split()[1]
        if line.startswith("v "):
            for x in line.split()[1:]:
                x = int(x)
                if x > 0:
                    val.add(x)
    if status != "SATISFIABLE":
        print("solver output is not SATISFIABLE:", status)
        return 2
    sims = [P.facets[f] for f in fids]
    verts = sorted({x for s in sims for x in s})
    nv = [0]

    def new():
        nv[0] += 1
        return nv[0]

    # same allocation order as bounded_chain_cnf.build
    y = {(t, x, a): new() for t in range(L + 1) for x in range(len(verts)) for a in range(n)}
    phi = []
    for t in range(L + 1):
        m = {}
        for x, v in enumerate(verts):
            img = [a for a in range(n) if y[t, x, a] in val]
            if len(img) != 1:
                print("BAD: phi_%d not single-valued at vertex %d: %s" % (t, v, img))
                return 1
            m[v] = img[0]
        phi.append(m)
    # generated subcomplex: all faces of the listed product facets
    D = set()
    for f in sims:
        for r in range(1, len(f) + 1):
            for c in itertools.combinations(f, r):
                D.add(tuple(sorted(c)))
    KF = set()
    for f in K.facets:
        for r in range(1, len(f) + 1):
            for c in itertools.combinations(f, r):
                KF.add(frozenset(c))

    def simplex(S):
        return frozenset(S) in KF

    bad = []
    for t in range(L + 1):
        if not all(simplex({phi[t][x] for x in s}) for s in D):
            bad.append(("phi_%d not simplicial" % t,))
    for t in range(L):
        if not all(simplex({phi[t][x] for x in s} | {phi[t + 1][x] for x in s}) for s in D):
            bad.append(("phi_%d, phi_%d not contiguous" % (t, t + 1),))
    if any(phi[0][v] != v // n for v in verts):
        bad.append(("phi_0 != pi_1",))
    if any(phi[L][v] != v % n for v in verts):
        bad.append(("phi_L != pi_2",))
    if bad:
        print("BAD", bad)
        return 1
    print("OK: verified contiguity chain of length %d on D (|D| = %d faces, all dimensions)" % (L, len(D)))
    return 0


if __name__ == "__main__":
    sys.exit(main())

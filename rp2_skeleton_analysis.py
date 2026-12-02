#!/usr/bin/env python3
"""Reproducible Section 5 analysis of 1- and 2-skeleton rigidity on RP^2_6 x RP^2_6.

Reproduces from `results/learned_rigid_rp2.json`:
  - |Aut(RP^2_6)| = 60, and among the 2 * 60^2 = 7,200 factor-permuting maps
    (alpha x beta) and tau o (alpha x beta), only {id, tau} preserves RP^2_6 x RP^2_6;
  - all 431 learned rigid 4-simplex sets are rigid on their 2-skeleton via Flag_2;
  - 1-skeleton rigidity counts at explicit BFS caps (71 at 30,000; 129 at 200,000;
    151 at 300,000; 0 returning DOMAIN);
  - fast skeleton compression (71 sets at cap 30,000 minimized to 128 swap-closed
    1-skeleton cuts, plus 720 swap-closed 2-skeleton triangle cuts from the
    remaining 360 sets = 848 skeleton+swap cuts per class), and optional CP-SAT
    verification (`--check-k5-sat`) that the k = 5 outer relaxation remains SAT.
"""
import argparse
from itertools import combinations
import json
from pathlib import Path

import exact
import sc
import skel

ROOT = Path(__file__).resolve().parent


def analyze_rp2_skeleton(check_1skel_caps=False, check_k5_sat=False, workers=4):
    K = sc.Complex(sc.COMPLEXES["rp2"])
    P = sc.Product(K)
    auts, prod_auts = skel.factor_preserving_product_automorphisms(P)

    recs = json.loads((ROOT / "results" / "learned_rigid_rp2.json").read_text(encoding="utf-8"))
    rigids = sorted({tuple(sorted(r["facets"])) for r in recs if r.get("verdict") == "RIGID"})

    rigid_2skel = 0
    for fids in rigids:
        tris = {tuple(sorted(t)) for f in fids for t in combinations(P.facets[f], 3)}
        v2, _ = skel.decide_skel(P, tris, limit=400_000)
        if v2 == "RIGID":
            rigid_2skel += 1

    edge_cores = set()
    tri_cores = set()
    n_edge_30k = 0
    for fids in rigids:
        edges = sorted({tuple(sorted(e)) for f in fids for e in combinations(P.facets[f], 2)})
        v1, _ = exact.decide(P, edges, limit=30_000)
        if v1 == "RIGID":
            n_edge_30k += 1
            cur = list(edges)
            i = 0
            while i < len(cur):
                trial = cur[:i] + cur[i + 1 :]
                if trial and exact.decide(P, trial, limit=15_000)[0] == "RIGID":
                    cur = trial
                else:
                    i += 1
            c = tuple(cur)
            edge_cores.add(c)
            edge_cores.add(tuple(sorted(skel.swap_simp(K.n, s) for s in c)))
        else:
            tris = tuple(sorted({tuple(sorted(t)) for f in fids for t in combinations(P.facets[f], 3)}))
            tri_cores.add(tris)
            tri_cores.add(tuple(sorted(skel.swap_simp(K.n, s) for s in tris)))

    out = {
        "aut_rp2_order": len(auts),
        "factor_permuting_candidates": 2 * len(auts) * len(auts),
        "product_preserving_automorphisms": len(prod_auts),
        "learned_4simplex_rigid_sets": len(rigids),
        "rigid_on_2skeleton": rigid_2skel,
        "proved_rigid_on_1skeleton_cap_30k": n_edge_30k,
        "unique_min_1skel_cores_with_swap": len(edge_cores),
        "unique_2skel_cores_with_swap": len(tri_cores),
        "total_skeleton_swap_cuts": len(edge_cores) + len(tri_cores),
    }

    if check_1skel_caps:
        c200 = 0
        c300 = 0
        dom = 0
        for fids in rigids:
            edges = sorted({tuple(sorted(e)) for f in fids for e in combinations(P.facets[f], 2)})
            v, info = exact.decide(P, edges, limit=300_000, collapse=True)
            if v == "DOMAIN":
                dom += 1
            elif v == "RIGID":
                c300 += 1
                if int(info[1]) <= 200_000:
                    c200 += 1
        out["proved_rigid_on_1skeleton_cap_200k"] = c200
        out["proved_rigid_on_1skeleton_cap_300k"] = c300
        out["domain_on_1skeleton"] = dom

    if check_k5_sat:
        import cegar

        outer5 = cegar.Outer(P, 5)
        for c in sorted(edge_cores):
            outer5.forbid_simplices(c)
        for c in sorted(tri_cores):
            outer5.forbid_simplices(c)
        status, _, wall_s = outer5.solve(30.0, workers)
        out["k5_outer_status_with_848_cuts"] = status
        out["k5_outer_wall_s"] = round(wall_s, 3)

    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check-1skel-caps", action="store_true", help="Run full 200k/300k 1-skeleton BFS cap count (~2 min)")
    ap.add_argument("--check-k5-sat", action="store_true", help="Verify k=5 outer CP-SAT satisfiability under the 848 cuts (requires ortools)")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    exact.build()
    res = analyze_rp2_skeleton(
        check_1skel_caps=args.check_1skel_caps,
        check_k5_sat=args.check_k5_sat,
        workers=args.workers,
    )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()

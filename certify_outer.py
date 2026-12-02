"""Re-solve the avoidance instance from scratch: k classes, Z2-winding, rigid graphs,
and the specified rigid facet sets. Runs multiple seeds/worker counts plus an ablation
dropping the learned rigid sets.

Usage:
  python3 certify_outer.py [complex] [k] [rigid_sets.json] [--tmax SECONDS] [--out OUT.json]
Defaults to: torus 4 results/torus_k4_certificate_rigid_sets.json
"""
import argparse
import json
import time

from ortools.sat.python import cp_model

import cegar
from sc import COMPLEXES, Complex, Product


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("name", nargs="?", default="torus")
    ap.add_argument("k", nargs="?", type=int, default=4)
    ap.add_argument("rigid_json", nargs="?", default=None)
    ap.add_argument("--tmax", type=float, default=600.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out", default=None, help="Optional JSON output path")
    args = ap.parse_args()

    rigid_path = args.rigid_json
    if rigid_path is None:
        if args.name == "torus" and args.k == 4:
            rigid_path = "results/torus_k4_certificate_rigid_sets.json"
        else:
            rigid_path = f"results/learned_rigid_{args.name}.json"

    K = Complex(COMPLEXES[args.name])
    P = Product(K)
    with open(rigid_path, encoding="utf-8") as fh:
        raw = json.load(fh)
    L = [l["facets"] for l in raw if l.get("verdict", "RIGID") == "RIGID"]
    print(args.name, "k", args.k, "rigid sets", len(L), [len(x) for x in L])

    res = {}
    w_multi = max(1, int(args.workers))
    for label, use_learned in [("full", True), ("no_learned", False)]:
        for seed, w in [(1, w_multi), (7, w_multi), (13, 1)]:
            O = cegar.Outer(P, args.k, L if use_learned else [])
            s = cp_model.CpSolver()
            s.parameters.max_time_in_seconds = args.tmax
            s.parameters.num_workers = w
            s.parameters.random_seed = seed
            t = time.time()
            st = s.Solve(O.m)
            print(label, "seed", seed, "workers", w, s.StatusName(st), f"{time.time()-t:.1f}s", flush=True)
            res[f"{label}_s{seed}_w{w}"] = s.StatusName(st)
            if not use_learned:
                break

    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1)
    else:
        print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Fast deterministic verification gate for simplicial-complexity-exact.

Verifies in ~8 seconds (stdlib Python + C compiler for ccbfs.c; no CP-SAT or
CaDiCaL solve required):
  1. ccbfs compiles cleanly from ccbfs.c; Complex/Product/graph/H^1(Z_2) counts,
     minimal non-face sizes (<= 3), and product automorphisms reproduce.
  2. Explicit 3-domain cover of Mobius x Mobius passes independent verification,
     and adversarial certificate mutations fail closed.
  3. Both Csaszar torus k=4 certificate sets are proved exactly RIGID by
     collapsed ccbfs, uncollapsed ccbfs (874,552 and 1,047,420 maps), and
     pure-Python naive_bfs_check on both pi_1 and pi_2 sides of strong-collapsed
     cores, while passing the integral H^1(T^2; Z) winding test (zwind.py).
  4. Independent DIMACS CNF generation (cnf_cert.py) matches results/drat/torus_k4.cnf
     and results/drat/SHA256SUMS byte-for-byte, with verified DRAT/LRAT logs.
  5. All 11 unique bounded-L unsoundness counterexamples (hemi-icosahedron and
     Csaszar torus) admit explicit verified contiguity chains of 35-59 links, and
     solver-free multi-vertex BFS on all 8 6-to-8-vertex collapsed cores proves
     exact contiguity distances 14-19 and Simp cardinalities.
  6. Exact 2-flag completion Flag_2(S) matches brute force (including isolated
     vertices), yields 0 false positives on valid domains, verifies 431/431
     2-skeleton rigidity on RP^2_6, and certifies the inclusion-minimal 9-vertex,
     14-edge homotopic-yet-rigid 1-skeleton subcomplex G_9 (|[pi_1]|=1, |[pi_2]|=28,200).
  7. Bounded-chain certificates (v1.0.1): results/bounded_chain/ files match its
     SHA256SUMS, every archived bounded-chain CNF regenerates byte-for-byte from
     bounded_chain_cnf.py, the committed drat-trim / lrat-check / cake_lpr logs say
     VERIFIED, and the archived L = 17 SAT models for the five starred torus rows
     decode to contiguity chains checked from the definitions by check_chain_model.py.
"""
from collections import deque
import copy
import hashlib
from itertools import combinations, product
import json
import lzma
from pathlib import Path
import random
import tempfile
import unittest

import cnf_cert
import exact
import naive_bfs_check
import sc
import skel
import verify_cover
import zwind

ROOT = Path(__file__).resolve().parent


def verify_chain_from_def(P, fids, maps):
    K = P.K
    for f in fids:
        sig = P.facets[f]
        for mp in maps:
            if not K.is_face({mp[p] for p in sig}):
                return False
        for i in range(len(maps) - 1):
            if not K.is_face({maps[i][p] for p in sig} | {maps[i + 1][p] for p in sig}):
                return False
    for p in maps[0]:
        if maps[0][p] != P.p1(p) or maps[-1][p] != P.p2(p):
            return False
    return True


def count_simplicial_maps_on_core(K, col):
    """Exact cardinality |Simp(C, K)| on a small collapsed complex C."""
    pts = sorted({x for s in col for x in s})
    idx = {x: i for i, x in enumerate(pts)}
    loc_sims = [tuple(sorted(idx[x] for x in s)) for s in col]
    sims_end = [[] for _ in range(len(pts))]
    for s in loc_sims:
        sims_end[s[-1]].append(s)
    isf = [0] * (1 << K.n)
    for mask in range(1 << K.n):
        vs = [v for v in range(K.n) if (mask >> v) & 1]
        isf[mask] = 1 if (not vs or K.is_face(vs)) else 0

    cur = [0] * len(pts)
    total = 0

    def rec(i):
        nonlocal total
        if i == len(pts):
            total += 1
            return
        for v in range(K.n):
            cur[i] = v
            ok = True
            for s in sims_end[i]:
                m = 0
                for u in s:
                    m |= 1 << cur[u]
                if not isf[m]:
                    ok = False
                    break
            if ok:
                rec(i + 1)

    rec(0)
    return pts, total


def exact_core_multivertex_distance(P, fids):
    """Solver-free exact shortest contiguity-chain length between pi_1|_C and pi_2|_C
    on the strong-collapsed subcomplex C <= <fids>, allowing arbitrary simultaneous
    multi-vertex moves phi ~_1 psi at every step."""
    K = P.K
    n = K.n
    col = exact.strong_collapse([P.facets[f] for f in fids])
    pts = sorted({x for s in col for x in s})
    m = len(pts)
    idx = {x: i for i, x in enumerate(pts)}
    loc_sims = [tuple(sorted(idx[x] for x in s)) for s in col]

    isf = [0] * (1 << n)
    for mask in range(1 << n):
        vs = [v for v in range(n) if (mask >> v) & 1]
        isf[mask] = 1 if (not vs or K.is_face(vs)) else 0

    start = tuple(x // n for x in pts)
    goal = tuple(x % n for x in pts)
    if start == goal:
        return 0

    dist = {start: 0}
    q = deque([start])
    while q:
        st = q.popleft()
        d = dist[st]
        st_masks = []
        v_allow = [(1 << n) - 1] * m
        for s in loc_sims:
            sm = 0
            for u in s:
                sm |= 1 << st[u]
            st_masks.append(sm)
            ok_v = 0
            for b in range(n):
                if isf[sm | (1 << b)]:
                    ok_v |= 1 << b
            for u in s:
                v_allow[u] &= ok_v

        sims_end_masks = [[] for _ in range(m)]
        for s, sm in zip(loc_sims, st_masks):
            sims_end_masks[s[-1]].append((s, sm))

        cur = [0] * m
        found_goal = False

        def backtrack(i):
            nonlocal found_goal
            if found_goal:
                return
            if i == m:
                nxt = tuple(cur)
                if nxt not in dist:
                    dist[nxt] = d + 1
                    if nxt == goal:
                        found_goal = True
                        return
                    q.append(nxt)
                return
            allow_i = v_allow[i]
            while allow_i:
                tz = (allow_i & -allow_i).bit_length() - 1
                allow_i &= allow_i - 1
                cur[i] = tz
                ok = True
                for s, sm in sims_end_masks[i]:
                    union_m = sm
                    for u in s:
                        union_m |= 1 << cur[u]
                    if not isf[union_m]:
                        ok = False
                        break
                if ok:
                    backtrack(i + 1)
                    if found_goal:
                        return

        backtrack(0)
        if found_goal:
            return dist[goal]
    return -1


class SimplicialComplexityCertificatesTest(unittest.TestCase):
    def test_01_build_complex_counts_and_product_symmetries(self):
        exact.build()
        self.assertTrue(Path(exact.BIN).is_file())
        expected = {
            "mobius": (5, 5, 150, 150, 1, 3),
            "rp2": (6, 10, 600, 362, 1, 3),
            "torus": (7, 14, 1176, 686, 2, 3),
            "klein": (8, 16, 1536, 1194, 2, 3),
        }
        for name, (nv, nf, pnf, ngraphs, h1, max_mn) in expected.items():
            K = sc.Complex(sc.COMPLEXES[name])
            self.assertEqual(sorted(exact.strong_collapse(K.facets)), sorted(K.facets))
            P = sc.Product(K)
            ws = sc.nondecreasing_simplicial_maps(K)
            self.assertEqual(
                (K.n, len(K.facets), P.nf, 2 * len(ws), len(sc.z2_cocycle(K)), max(len(x) for x in K.minnon)),
                (nv, nf, pnf, ngraphs, h1, max_mn),
            )
            if name == "rp2":
                auts, prod_auts = skel.factor_preserving_product_automorphisms(P)
                self.assertEqual(len(auts), 60)
                self.assertEqual(len(prod_auts), 2)

    def test_02_mobius_cover_and_adversarial_rejections(self):
        cov_path = ROOT / "results" / "cover_mobius_k3.json"
        verify_cover.main(str(cov_path), expected_name="mobius", expected_k=3)
        orig = json.loads(cov_path.read_text(encoding="utf-8"))

        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            p_wrong_name = tmp_dir / "cover_torus_k3.json"
            p_wrong_name.write_text(json.dumps(orig), encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_cover.main(str(p_wrong_name))

            p_wrong_k = tmp_dir / "cover_mobius_k2.json"
            p_wrong_k.write_text(json.dumps(orig), encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_cover.main(str(p_wrong_k))

            bad_uncov = copy.deepcopy(orig)
            bad_uncov["classes"][0].pop()
            p_uncov = tmp_dir / "cover_mobius_k3.json"
            p_uncov.write_text(json.dumps(bad_uncov), encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_cover.main(str(p_uncov))

            bad_end = copy.deepcopy(orig)
            first_key = next(iter(bad_end["chains"][0][0]))
            bad_end["chains"][0][0][first_key] = (bad_end["chains"][0][0][first_key] + 1) % 5
            p_uncov.write_text(json.dumps(bad_end), encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_cover.main(str(p_uncov))

            bad_jump = copy.deepcopy(orig)
            bad_jump["chains"][0] = [bad_jump["chains"][0][0], bad_jump["chains"][0][-1]]
            p_uncov.write_text(json.dumps(bad_jump), encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_cover.main(str(p_uncov))

    def test_03_torus_k4_rigidity_both_sides_and_integral_winding(self):
        K = sc.Complex(sc.COMPLEXES["torus"])
        P = sc.Product(K)
        cert_sets = json.loads((ROOT / "results" / "torus_k4_certificate_rigid_sets.json").read_text(encoding="utf-8"))
        self.assertEqual([e["facets"] for e in cert_sets], [[41, 158, 227, 247, 362], [40, 85, 175, 362]])

        expected_collapsed = [7, 5]
        expected_uncollapsed = [874552, 1047420]
        kf = [tuple(sorted(f)) for f in naive_bfs_check.FACETS["torus"]]

        z_us = zwind.z_cocycles(K)
        self.assertEqual(len(z_us), 2)

        for entry, col_sz, uncol_sz in zip(cert_sets, expected_collapsed, expected_uncollapsed):
            fids = entry["facets"]
            sims = [P.facets[f] for f in fids]

            verdict_c, info_c = exact.decide_chain(P, fids, limit=1_000_000)
            self.assertEqual((verdict_c, int(info_c[1])), ("RIGID", col_sz))

            verdict_u, info_u = exact.decide(P, sims, limit=2_000_000, collapse=False)
            self.assertEqual((verdict_u, int(info_u[1])), ("RIGID", uncol_sz))

            core = exact.strong_collapse(sims)
            p1_pairs = [tuple((x // K.n, x % K.n) for x in s) for s in core]
            p2_pairs = [tuple((x % K.n, x // K.n) for x in s) for s in core]
            self.assertEqual(naive_bfs_check.component_contains(kf, p1_pairs, limit=10_000), ("RIGID", col_sz))
            self.assertEqual(naive_bfs_check.component_contains(kf, p2_pairs, limit=10_000), ("RIGID", col_sz))

            self.assertIsNone(zwind.mismatch_cycles(P, fids, z_us))

    def test_04_torus_k4_cnf_and_proof_logs(self):
        cert_sets = json.loads((ROOT / "results" / "torus_k4_certificate_rigid_sets.json").read_text(encoding="utf-8"))
        nvars, clauses, ngraphs = cnf_cert.build("torus", 4, [e["facets"] for e in cert_sets])
        self.assertEqual((nvars, len(clauses), ngraphs), (17836, 109769, 686))

        rendered = (
            f"c torus k=4 graphs={ngraphs} rigid_sets={len(cert_sets)}\n"
            f"p cnf {nvars} {len(clauses)}\n"
            + "".join(" ".join(map(str, c)) + " 0\n" for c in clauses)
        ).encode()
        gen_sha = hashlib.sha256(rendered).hexdigest()

        cnf_path = ROOT / "results" / "drat" / "torus_k4.cnf"
        disk_sha = hashlib.sha256(cnf_path.read_bytes()).hexdigest()
        self.assertEqual(gen_sha, disk_sha)
        self.assertEqual(disk_sha, "0b0a08b293796fba94c92bc29ae57d73f6f91a23cee5b2b09dc8dc2260bd2dec")

        sums = {}
        for line in (ROOT / "results" / "drat" / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            digest, fname = line.split()
            self.assertRegex(digest, r"^[0-9a-f]{64}$")
            sums[fname] = digest
        self.assertEqual(set(sums), {"torus_k4.cnf", "torus_k4.drat", "torus_k4.lrat"})
        self.assertEqual(sums["torus_k4.cnf"], disk_sha)

        drat_log = (ROOT / "results" / "drat" / "drat_trim_check.log").read_text(encoding="utf-8")
        lrat_log = (ROOT / "results" / "drat" / "lrat_check.log").read_text(encoding="utf-8")
        self.assertIn("17836 variables and 109769 clauses", drat_log)
        self.assertRegex(drat_log, r"(?m)^\s*s VERIFIED\s*$")
        self.assertRegex(lrat_log, r"(?m)^c VERIFIED\s*$")

    def test_05_bounded_length_unsoundness_and_all_solver_free_lower_bounds(self):
        unique_witnesses = 0
        for cname in ("rp2", "torus"):
            K = sc.Complex(sc.COMPLEXES[cname])
            P = sc.Product(K)
            records = json.loads((ROOT / "results" / f"learned_rigid_{cname}.json").read_text(encoding="utf-8"))
            seen = set()
            for rec in records:
                if rec.get("verdict") != "DOMAIN":
                    continue
                key = tuple(rec["facets"])
                if key in seen:
                    continue
                seen.add(key)
                verdict, maps = exact.decide_chain(P, rec["facets"], limit=3_000_000)
                self.assertEqual(verdict, "DOMAIN")
                self.assertTrue(verify_chain_from_def(P, rec["facets"], maps))
                links = len(maps) - 1
                self.assertEqual(links, rec["chain_links_found"])
                self.assertGreater(links, rec["L"])
                unique_witnesses += 1
        self.assertEqual(unique_witnesses, 11)

        rK = sc.Complex(sc.COMPLEXES["rp2"])
        rP = sc.Product(rK)
        tK = sc.Complex(sc.COMPLEXES["torus"])
        tP = sc.Product(tK)

        # Verify exact collapsed vertex sets and |Simp(C, K)| in Theorem 1
        pts_c5, nsimp_c5 = count_simplicial_maps_on_core(tK, exact.strong_collapse([tP.facets[f] for f in [87, 190, 267, 278, 459]]))
        self.assertEqual([(x // 7, x % 7) for x in pts_c5], [(1, 0), (2, 3), (3, 4), (4, 3), (5, 6), (6, 5)])
        self.assertEqual(nsimp_c5, 47089)

        pts_c6, nsimp_c6 = count_simplicial_maps_on_core(tK, exact.strong_collapse([tP.facets[f] for f in [124, 169, 259, 393, 451, 486]]))
        self.assertEqual([(x // 7, x % 7) for x in pts_c6], [(1, 0), (2, 0), (3, 1), (4, 2), (5, 5), (6, 6)])
        self.assertEqual(nsimp_c6, 74431)

        pts_cp6, nsimp_cp6 = count_simplicial_maps_on_core(rK, exact.strong_collapse([rP.facets[f] for f in [47, 217, 267, 380, 403, 427]]))
        self.assertEqual([(x // 6, x % 6) for x in pts_cp6], [(1, 0), (1, 1), (2, 3), (2, 4), (3, 3), (4, 3), (5, 4), (5, 5)])
        self.assertEqual(nsimp_cp6, 332496)

        # Verify all 8 solver-free dist_C entries in Table 1
        expected_table1_dist = [
            (rP, [47, 217, 267, 380, 403, 427], 19),
            (rP, [35, 112, 167, 442, 444, 486], 19),
            (tP, [87, 190, 267, 278, 459], 15),
            (tP, [124, 169, 259, 393, 451, 486], 17),
            (tP, [10, 100, 191, 300, 361, 370], 15),
            (tP, [92, 182, 190, 307, 400, 450], 15),
            (tP, [10, 100, 218, 272, 361, 368], 15),
            (tP, [40, 85, 175, 243, 265, 333, 357, 372], 14),
        ]
        for P_obj, fids, exp_d in expected_table1_dist:
            self.assertEqual(exact_core_multivertex_distance(P_obj, fids), exp_d)

    def test_06_flag2_2skeleton_and_rp2_1skel_core(self):
        rng = random.Random(20261201)
        for _ in range(25):
            verts = list(range(8))
            edges = [e for e in combinations(verts, 2) if rng.random() < 0.55]
            edge_s = set(edges)
            tris = [
                t
                for t in combinations(verts, 3)
                if (t[0], t[1]) in edge_s and (t[0], t[2]) in edge_s and (t[1], t[2]) in edge_s and rng.random() < 0.5
            ]
            tri_s = set(tris)
            bf = [
                frozenset(sub)
                for r in range(1, 9)
                for sub in combinations(verts, r)
                if all(e in edge_s for e in combinations(sub, 2)) and all(t in tri_s for t in combinations(sub, 3))
            ]
            self.assertEqual(
                sorted(tuple(sorted(s)) for s in exact.maximal(bf)),
                sorted(skel.flag2_maximal(tris, edges, verts)),
            )

        # Zero false positives on Mobius 3-cover domains
        mP = sc.Product(sc.Complex(sc.COMPLEXES["mobius"]))
        mob_cov = json.loads((ROOT / "results" / "cover_mobius_k3.json").read_text(encoding="utf-8"))
        for cls in mob_cov["classes"]:
            tris = {tuple(sorted(t)) for f in cls for t in combinations(mP.facets[f], 3)}
            verdict, _ = skel.decide_skel(mP, tris)
            self.assertEqual(verdict, "DOMAIN")

        # Verify all 431 learned rigid 4-simplex sets on RP^2_6 are rigid on their 2-skeleton
        rK = sc.Complex(sc.COMPLEXES["rp2"])
        rP = sc.Product(rK)
        rp2_recs = json.loads((ROOT / "results" / "learned_rigid_rp2.json").read_text(encoding="utf-8"))
        rp2_rigids = sorted({tuple(sorted(r["facets"])) for r in rp2_recs if r.get("verdict") == "RIGID"})
        self.assertEqual(len(rp2_rigids), 431)
        for fids in rp2_rigids:
            tris = {tuple(sorted(t)) for f in fids for t in combinations(rP.facets[f], 3)}
            v2, _ = skel.decide_skel(rP, tris, limit=400_000)
            self.assertEqual(v2, "RIGID")

        # Inclusion-minimal 9-vertex, 14-edge homotopic-yet-rigid 1-skeleton core on RP^2_6
        g9 = json.loads((ROOT / "results" / "rp2_1skel_rigid_core.json").read_text(encoding="utf-8"))
        edges = [tuple(e) for e in g9["edges"]]
        self.assertEqual(len(edges), 14)
        self.assertEqual(len({x for e in edges for x in e}), 9)
        prod_edges = set(rP.edges)
        for e in edges:
            self.assertIn(e, prod_edges)

        vc, ic = exact.decide(rP, edges, limit=500_000, collapse=True)
        vu, iu = exact.decide(rP, edges, limit=500_000, collapse=False)
        self.assertEqual((vc, int(ic[1])), ("RIGID", 1))
        self.assertEqual((vu, int(iu[1])), ("RIGID", 1))

        kf = [tuple(sorted(f)) for f in naive_bfs_check.FACETS["rp2"]]
        p1_pairs = [((a // 6, a % 6), (b // 6, b % 6)) for a, b in edges]
        p2_pairs = [((a % 6, a // 6), (b % 6, b // 6)) for a, b in edges]
        self.assertEqual(naive_bfs_check.component_contains(kf, p1_pairs, limit=50_000), ("RIGID", g9["pi1_component_size"]))
        self.assertEqual(naive_bfs_check.component_contains(kf, p2_pairs, limit=50_000), ("RIGID", g9["pi2_component_size"]))
        self.assertEqual((g9["pi1_component_size"], g9["pi2_component_size"]), (1, 28200))

        # Passes H^1(RP^2_6; Z_2) coboundary test with explicit manuscript potential
        u = sc.z2_cocycle(rK)[0]
        one_pts = {1 * 6 + 2, 5 * 6 + 4}
        for a, b in edges:
            qa = 1 if a in one_pts else 0
            qb = 1 if b in one_pts else 0
            c = sc.u_of(u, rP.p1(a), rP.p1(b)) ^ sc.u_of(u, rP.p2(a), rP.p2(b))
            self.assertEqual(qa ^ qb, c)

        # Inclusion-minimal: removing any single edge yields a contiguity domain
        for i in range(len(edges)):
            sub = edges[:i] + edges[i + 1 :]
            vs, _ = exact.decide(rP, sub, limit=500_000, collapse=False)
            self.assertEqual(vs, "DOMAIN")

        # Cell-by-cell verification of Proposition 4's 9-row link-neighborhood table
        expected_prop4_table = [
            ((0, 1), {2, 4, 5}, [{0, 1, 2, 3}, {0, 3, 4, 5}, {0, 1, 4, 5}], {0}),
            ((1, 2), {2, 4, 5}, [{0, 1, 2, 4}, {1, 2, 3, 4}, {0, 1, 3, 5}], {1}),
            ((2, 3), {1, 3, 5}, [{0, 1, 2, 4}, {0, 2, 3, 5}, {2, 3, 4, 5}], {2}),
            ((2, 4), {0, 4, 5}, [{0, 1, 2, 3}, {1, 2, 4, 5}, {2, 3, 4, 5}], {2}),
            ((3, 3), {2, 4, 5}, [{0, 2, 3, 5}, {0, 1, 3, 4}, {1, 2, 3, 5}], {3}),
            ((4, 3), {0, 1, 5}, [{0, 3, 4, 5}, {1, 2, 3, 4}, {0, 2, 4, 5}], {4}),
            ((4, 4), {2, 3, 5}, [{1, 2, 4, 5}, {0, 1, 3, 4}, {0, 2, 4, 5}], {4}),
            ((5, 4), {1, 2, 4}, [{0, 1, 3, 5}, {2, 3, 4, 5}, {0, 2, 4, 5}], {5}),
            ((5, 5), {0, 2, 3, 4}, [{0, 1, 4, 5}, {2, 3, 4, 5}, {1, 2, 3, 5}, {0, 2, 4, 5}], {5}),
        ]
        g9_adj = {}
        for a, b in edges:
            g9_adj.setdefault(a, []).append(b)
            g9_adj.setdefault(b, []).append(a)
        for (ga, gb), exp_p1_nbrs, exp_sets, exp_inter in expected_prop4_table:
            pt = ga * 6 + gb
            p1_nbrs = sorted({y // 6 for y in g9_adj[pt]})
            self.assertEqual(set(p1_nbrs), exp_p1_nbrs)
            actual_sets = [{b for b in range(6) if rK.is_face({ga, v, b})} for v in p1_nbrs]
            self.assertEqual(actual_sets, exp_sets)
            inter = set(range(6))
            for s_v in actual_sets:
                inter &= s_v
            self.assertEqual(inter, exp_inter)

    def test_07_bounded_chain_certificates(self):
        import subprocess
        import sys
        bc = ROOT / "results" / "bounded_chain"
        archived, decompressed = {}, {}
        for line in (bc / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                parts = line[1:].split()
                if len(parts) == 2 and len(parts[0]) == 64:
                    decompressed[parts[1]] = parts[0]
                continue
            digest, fname = line.split()
            archived[fname] = digest
        for fname, digest in archived.items():
            self.assertEqual(hashlib.sha256((bc / fname).read_bytes()).hexdigest(), digest, fname)

        sys.path.insert(0, str(bc))
        import bounded_chain_cnf
        instances = []
        for line in (bc / "INSTANCES.tsv").read_text(encoding="utf-8").splitlines():
            if line.startswith("#") or not line.strip():
                continue
            tag, nm, L, fids = line.split("\t")[:4]
            instances.append((tag, nm, int(L), [int(x) for x in fids.split(",")]))
        self.assertEqual(len(instances), 8)
        for tag, nm, L, fids in instances:
            with tempfile.TemporaryDirectory() as td:
                out = Path(td) / "regen.cnf"
                subprocess.run([sys.executable, str(bc / "bounded_chain_cnf.py"), nm, str(L), str(out),
                                ",".join(map(str, fids))], check=True, capture_output=True)
                regen = out.read_bytes()
            stored = lzma.decompress((bc / f"{tag}.cnf.xz").read_bytes())
            self.assertEqual(regen, stored, tag)
            self.assertEqual(hashlib.sha256(stored).hexdigest(), decompressed[f"{tag}.cnf"], tag)
            for ext in ("drat", "lrat"):
                data = lzma.decompress((bc / f"{tag}.{ext}.xz").read_bytes())
                self.assertEqual(hashlib.sha256(data).hexdigest(), decompressed[f"{tag}.{ext}"], tag)
            self.assertRegex((bc / f"{tag}.drattrim.log").read_text(), r"(?m)^s VERIFIED\s*$")
            self.assertRegex((bc / f"{tag}.lratcheck.log").read_text(), r"(?m)^c VERIFIED\s*$")
            self.assertRegex((bc / f"{tag}.cakelpr.log").read_text(), r"(?m)^s VERIFIED UNSAT\s*$")

        starred = ["87,190,267,278,459", "10,100,191,300,361,370", "92,182,190,307,400,450",
                   "10,100,218,272,361,368", "40,85,175,243,265,333,357,372"]
        for fids in starred:
            model = bc / "sat_upper_bounds" / ("torus_L17_" + fids.replace(",", "-") + ".model")
            r = subprocess.run([sys.executable, str(bc / "check_chain_model.py"), "torus", "17", fids, str(model)],
                               capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("OK: verified contiguity chain of length 17", r.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)

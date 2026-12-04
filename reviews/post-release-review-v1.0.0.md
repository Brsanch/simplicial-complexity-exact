# Post-release review: "Exact Contiguity-Domain Decisions and a Certified Lower Bound for Strict Simplicial Complexity"

Date: 2026-12-03 (MT). Reviewed package: public `origin/main` = 27ffa62 (v1.0.0 release commit 765e419 plus the Dec 1 README/CITATION/llms.txt Preprint label commit). The local unpushed commit 051b4d7 (Preprint title footnote) was not used and was left untouched.

## Frozen file hashes (sha256)
- paper/simplicial_complexity_note.pdf  52ee8f806a84cc0b6b5b3cd6df6f2896d7ac55ccbf097c74bbd5059837525c8b
- paper/simplicial_complexity_note.tex  12e93e7e340447c181b5c23f2286cc43263605af89d0af697e530dab787b94c8
- results/drat/torus_k4.cnf             0b0a08b293796fba94c92bc29ae57d73f6f91a23cee5b2b09dc8dc2260bd2dec

## Reviewer setup
Checklist: pre-submission review (freeze, cold review of claims/proofs/encoding/literature, evidence, gate).
Reviewer: an AI-assisted internal review, working from the frozen files and the public arXiv v1 of Perez-Flores (2611.33804v1, only version).
Independent recomputation: a separately written Python/SAT reimplementation (staircase product, strong collapse, single-vertex and multi-vertex contiguity BFS, bounded-length chain SAT with Cadical) was used to cross-check the repo's own checkers. Limitation: no separate-model reviewer session was run.

## Verdict
Sound on the headline results. SC_strict(T^2_7) >= 4 holds: the CNF matches the mathematical relaxation, the archived and regenerated DRAT/LRAT proofs verify, and a formally verified checker (cake_lpr) also accepts the LRAT. The exact decider propositions (single-vertex moves, strong-collapse invariance, two-skeleton/two-flag equivalence) are correct. Proposition on G_9 is correct. The bounded-length unsoundness theorem is correct for L <= 16 via the stated examples. There are precision and documentation problems, listed below; none overturns a headline result. A v1.0.1 with textual corrections is warranted; no correction of the main theorem is needed.

## Proof-check re-runs (torus_k4)
- Archived torus_k4.drat (sha256 3d8143d7...): drat-trim -> s VERIFIED (22726 core clauses, 512968 core lemmas, 0 RAT).
- Archived torus_k4.lrat (sha256 49ae72b0...): lrat-check -> c VERIFIED; cake_lpr -> s VERIFIED UNSAT.
- Fresh CaDiCaL 3.1.0 solve: UNSAT (exit 20); new DRAT -> drat-trim s VERIFIED, emitted LRAT -> lrat-check c VERIFIED, cake_lpr s VERIFIED UNSAT.
- kissat: s UNSATISFIABLE.
- The committed drat-trim log says "0 redundant literals"; the re-run says "720898 redundant literals". Both say VERIFIED; cosmetic.
- Ablation (Cadical): no learned sets SAT; Z1 only SAT; Z2 only SAT; both UNSAT. So both cores are needed, consistent with the paper.

## Findings

### Major
None.

### Moderate
M1. Section 3, paragraph after Table 1 (and Table 1 row for the 11-facet RP^2_6 set {47, 205, 219, 267, 369, 380, 403, 436, 460, 540, 562}, L_UNSAT = 32).
The text says this domain "has no chain of <= 32 links". The repo's own solver-free routine gives multi-vertex dist_C = 32 on its collapsed 13-vertex core, which yields only dist_D >= 32. Nothing archived certifies dist_D >= 33. The claim may still be true (L_UNSAT = 32 comes from a bounded CP-SAT run whose output is not archived).
Fix: either archive a checkable UNSAT certificate for "no chain of length <= 32 on D", or weaken to "dist_D >= 32" / say the bounded-L = 32 solver reported UNSAT.

M2. Table 1 footnote (starred rows) and abstract.
The footnote says CP-SAT proves dist_D > 16 on the uncollapsed D for the starred rows. No CP-SAT output or certificate for those runs is in the repo. The abstract says the explicit subcomplexes "admit no contiguity chain of sixteen or fewer links"; this is supported solver-free only for the rows with dist_C = 17 or 19 (torus {124,169,259,393,451,486}; RP^2_6 six-facet sets). For the starred rows the solver-free bound is only dist_C in {14, 15}.
Fix: archive the CP-SAT results or rephrase the abstract as "no contiguity chain of fourteen or fewer links" plus the stronger rows, or attach certificates.

### Minor
m1. Section 3, "vertex labelings and facet lists follow [perez2026]". The K facet sets agree with Perez-Flores' source (opti/src/gpu_sc.py), but the order differs: their torus list interleaves the two orbit families, and their staircase facets are ordered by increasing bitmask, while this repo groups the families and orders t-step positions lexicographically. Product facet indices differ in 392 of 1176 positions (torus) and 200 of 600 (RP^2_6). Internal consistency is fine. Fix: say the facet sets agree and state this repo's own ordering explicitly, so readers do not match indices across papers.

m2. Bibliography, gonzalez2018: URL https://nyjm.albany.edu/j/2018/24-15.html is article 24-15 (James West). Gonzalez's article is 24-16: https://nyjm.albany.edu/j/2018/24-16.html.

m3. Lemma (two homotopic-yet-rigid cores), statement: "|pi_1|_{Zbar_i}|, |pi_2|_{Zbar_i}|" has mismatched bars. Write |pi_1|_{Zbar_i}| and |pi_2|_{Zbar_i}| consistently.

m4. Trusted computing base: cites "CaDiCaL 2.0" (biere2024) while the solver used is CaDiCaL 1.5.3. Harmless, but say "CaDiCaL (described in ...)".

m5. Attribution: Perez-Flores already say a bounded-length solver's infeasibility "says nothing about longer chains" and call their lazy solver's UNSAT "a statement for chains of at most L links". The unsoundness theorem gives explicit counterexamples; it does not correct an error in that paper. One sentence acknowledging this would keep attribution precise. Optional: cite Ortiz-Lara-Gonzalez-Borat 2021 for the strict level-0 invariant, as Perez-Flores do.

m6. Section 5, RP^2_6 k = 5 counts (129 / 151 of 431 rigid on the 1-skeleton) depend on BFS caps and were not re-run here.

## Checks that passed
- Gate ./scripts/gate.sh on review-v1.0.1: 6/6 tests OK.
- Propositions: single-vertex-move characterization, strong-collapse invariance with chain lifting, two-skeleton/two-flag equivalence (including the manifold exception partial Delta^3): proofs checked line by line, no gap found. Randomized cross-check: collapsed vs uncollapsed decider agreed on all decided cases (including rigid learned sets); all lifted chains from decide_chain passed definition-level verification.
- Z1, Z2 rigidity: independent BFS on collapsed cores gives component sizes 7 and 5 and no path from pi1 to pi2; pure-Python uncollapsed naive_bfs_check gives RIGID with 874,552 and 1,047,420. Integral H^1(Z) winding: no mismatch. Both are connected.
- CNF: independent reconstruction reproduces the committed clause structure (counts 17836 vars, 109769 clauses; committed file equals cnf_cert.py output). The Z2 cocycle basis differs from the repo's by coboundaries but spans the same H^1, so the relaxation is equivalent. Presence variables p are only forced upward (x -> p), which only strengthens obstruction clauses, so UNSAT is sound. Classes may overlap, which only weakens, so UNSAT is sound.
- Unsoundness examples: all 11 chains (35 to 59 links) re-verified from the definition. All proper subsets of each of the 11 sets are domains, so each is deletion-minimal. Repo multi-vertex core distances: 14, 15, 15, 15, 15, 15, 17, 19, 19, 32. Independent SAT confirmed core distances 14 and 15 on three torus rows, and confirmed on the full D (no collapse) that no chain of length <= 16 exists for RP^2_6 {41,119,210,292,323,386,480,493,546} and {47,217,267,380,403,427}.
- G_9: all 14 edges are product edges; pi1 component size 1, pi2 component size 28,200; every 13-edge deletion is a domain; the Z2 cocycle is not a coboundary and the given q solves the coboundary equation on all 14 edges; hand-check table entries all recomputed correctly; G_9 connected with cycle rank 6.
- Literature: arXiv:2611.33804 has only v1 (25 Nov 2026). It states 3 <= SC_strict(Csaszar torus) <= 10 (its Table 4 "lower bound 4" counts domains). No later paper proving >= 4 was found.

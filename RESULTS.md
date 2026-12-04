# Detailed Experimental and Verification Summary

Full mathematical statements and self-contained proofs appear in [paper/simplicial_complexity_note.pdf](paper/simplicial_complexity_note.pdf).

## Summary of Surface Bounds (Subdivision Level 0)

| Complex $K$ | Reference bracket (arXiv:2611.33804) | Present repository | Notes |
|---|---|---|---|
| Möbius band ($M_5$) | $\mathrm{SC}_{\mathrm{strict}} = 2$ | $\mathrm{SC}_{\mathrm{strict}} = 2$ | 3-domain cover (`results/cover_mobius_k3.json`, chain lengths 9, 10, 5); $k=2$ infeasible |
| Császár torus ($T^2_7$) | $3 \le \mathrm{SC}_{\mathrm{strict}} \le 10$ | **$4 \le \mathrm{SC}_{\mathrm{strict}} \le 10$** | No 4-domain cover (`results/drat/torus_k4.cnf`, DRAT + LRAT verified); $k=5$ open after 65 CEGAR iterations / 299 exact cuts |
| Hemi-icosahedron ($\mathbb{RP}^2_6$) | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 5$ | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 5$ | $k=4$ infeasible from $\mathbb{Z}_2$-winding + 362 graphs; $k=5$ open after 431 4-simplex cuts and 848 1-/2-skeleton + swap cuts |
| Klein bottle ($K^2_8$, Cervone $24_2$) | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 9$ | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 9$ | $k=5$ outer avoidance relaxation unsolved at 600 s |

## 1. $\mathrm{SC}_{\mathrm{strict}}(T^2_7) \ge 4$ (DRAT/LRAT-Verified)

The $k = 4$ propositional relaxation (`cnf_cert.py`, `results/drat/torus_k4.cnf`, 17,836 variables, 109,769 clauses, SHA-256 `0b0a08b2...`) encodes:
- coverage of all 1,176 product 4-simplices by 4 classes (allowing class overlap, which only weakens the partition constraint) with symmetry breaking $x_{0,0} = 1$;
- per class, the $\mathbb{Z}_2$-cocycle coboundary condition across all 735 product edges for a basis of $H^1(T^2_7; \mathbb{Z}_2) \cong \mathbb{Z}_2^2$;
- avoidance of all 686 rigid self-map graphs $\Gamma_w, \Gamma_w^T$ ($343$ non-identity order-preserving simplicial maps $w : T^2_7 \to T^2_7$);
- avoidance of two exactly rigid facet sets (`results/torus_k4_certificate_rigid_sets.json`):
  - $Z_1 = [41, 158, 227, 247, 362]$ ($5$ facets, $16$ vertices; strong-collapsed component size $7$ on both sides; uncollapsed $\pi_1$ component size $874{,}552$);
  - $Z_2 = [40, 85, 175, 362]$ ($4$ facets, $15$ vertices; strong-collapsed component size $5$ on both sides; uncollapsed $\pi_1$ component size $1{,}047{,}420$).

Without $Z_1$ and $Z_2$, the remaining 109,761 clauses are satisfiable (CaDiCaL 2.8 s; CP-SAT 1 s). With $Z_1$ and $Z_2$, the formula is unsatisfiable (CaDiCaL 73 s; CP-SAT seeds 1, 7, 13 in 11–108 s). The DRAT proof checks with `drat-trim` (`s VERIFIED`, 22,726 core clauses, 512,968 core lemmas, 0 RAT lemmas) and the emitted LRAT proof checks with `lrat-check` (`c VERIFIED`). Both $Z_1$ and $Z_2$ pass the integral $H^1(T^2_7; \mathbb{Z}) \cong \mathbb{Z}^2$ coboundary test (`zwind.py`), so $|\pi_1|$ and $|\pi_2|$ are continuously homotopic on $|\overline{Z_i}| \to T^2 = K(\mathbb{Z}^2, 1)$.

## 2. Unsoundness of Bounded-Length Obstruction Learning

Eleven minimal bounded-$L$ unsatisfiable facet subsets encountered during CEGAR on $\mathbb{RP}^2_6$ ($6, 6, 9, 11$ facets; $L \in \{16, 32\}$) and $T^2_7$ ($5, 6, 6, 6, 6, 8, 10$ facets; $L = 16$) are genuine contiguity domains admitting verified chains of $35$–$59$ links (`results/learned_rigid_rp2.json`, `results/learned_rigid_torus.json`). Across all eight subsets whose strong-collapsed cores have $6$–$8$ vertices, solver-free multi-vertex BFS establishes exact minimum contiguity distances $14, 15, 17, 19$, including $15$ and $17$ on $\{87, 190, 267, 278, 459\}$ and $\{124, 169, 259, 393, 451, 486\}$ in $T^2_7 \times T^2_7$ and $19$ on $\{47, 217, 267, 380, 403, 427\}$ in $\mathbb{RP}^2_6 \times \mathbb{RP}^2_6$.

On the uncollapsed subcomplexes, `results/bounded_chain/` archives bounded-chain CNFs ("$D$ admits a contiguity chain of length $\le L$") with DRAT/LRAT unsatisfiability proofs, each checked by `drat-trim` (`s VERIFIED`), `lrat-check` (`c VERIFIED`), and the formally verified checker `cake_lpr` (`s VERIFIED UNSAT`). They certify $\mathrm{dist}_D > 16$ for the five starred Table 1 rows, the $\mathbb{RP}^2_6$ 9-facet row, and the $T^2_7$ 10-facet row, and $\mathrm{dist}_D > 32$ for the $11$-facet $\mathbb{RP}^2_6$ row. Checked SAT models at $L = 17$ (`results/bounded_chain/sat_upper_bounds/`) show $\mathrm{dist}_D = 17$ on each starred torus row. CNFs and proofs are stored xz-compressed; SHA-256 checksums are in `results/bounded_chain/SHA256SUMS`.

## 3. Skeleton-Level Rigidity Analysis on $\mathbb{RP}^2_6$ ($k = 5$)

Because every minimal non-face of $\mathbb{RP}^2_6$ has cardinality $3$, contiguity on any subcomplex $D \subseteq \mathbb{RP}^2_6 \times \mathbb{RP}^2_6$ is equivalent to contiguity on $\mathrm{Flag}_2(D^{(2)})$ (`skel.py`). Evaluating the 431 learned rigid 4-simplex sets of $\mathbb{RP}^2_6$ (`rp2_skeleton_analysis.py`):
- every one of the 431 sets is rigid on its 2-skeleton (verified via $\mathrm{Flag}_2$ + strong collapse + `ccbfs`);
- at least 129 of the 431 sets (71 within a 30,000-state BFS cap, 129 within 200,000, and 151 within 300,000, with 0 returning a domain) are already rigid on their 1-skeleton alone, yielding inclusion-minimal homotopic-yet-rigid graphs such as the 9-vertex, 14-edge graph $G_9$ (`results/rp2_1skel_rigid_core.json`), whose projections pass the $H^1(\mathbb{RP}^2_6; \mathbb{Z}_2)$ coboundary test while $[\pi_1|_{G_9}] = \{\pi_1|_{G_9}\}$ is a singleton ($|[\pi_2|_{G_9}]| = 28{,}200$);
- minimizing the 71 fast 1-skeleton cores into 128 swap-closed minimal 1-skeleton cuts and taking 720 swap-closed 2-skeleton triangle cuts on the remaining 360 sets (848 skeleton-level clauses per class) eliminates intra-prism 4-simplex substitutions, while leaving the $k = 5$ outer relaxation satisfiable (`4 <= SC_strict(RP^2_6) <= 5` remains open).

## Reproduce

- `./scripts/gate.sh` — compiles `ccbfs.c` and runs all 6 deterministic certificate test suites (~8 s).
- `python3 sc.py` — surface and product invariants.
- `python3 verify_cover.py results/cover_mobius_k3.json` — standalone cover checker.
- `python3 naive_bfs_check.py torus results/torus_k4_certificate_rigid_sets.json` — pure-Python uncollapsed BFS check.
- `python3 rp2_skeleton_analysis.py --check-1skel-caps` — reproduces Section 5 $\mathbb{RP}^2_6$ skeleton counts.

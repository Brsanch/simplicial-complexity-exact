# Exact Contiguity-Domain Decisions and a Certified Lower Bound for Strict Simplicial Complexity

> Preprint. Computer-verified, not formally verified.
>
> Archived release (including full `.drat` / `.lrat` proof files): [10.5281/zenodo.24735368](https://doi.org/10.5281/zenodo.24735368) (concept DOI `10.5281/zenodo.24735367`)
>
> Companion manuscript: [paper/simplicial_complexity_note.pdf](paper/simplicial_complexity_note.pdf) ([TeX source](paper/simplicial_complexity_note.tex))

This repository contains exact algorithms, verification scripts, and checkable certificates studying the **strict simplicial complexity** $\mathrm{SC}_{\mathrm{strict}}(K)$ (González's simplicial complexity at barycentric subdivision level zero) of vertex-minimal surface triangulations, building on M. Perez and J. Flores, *"Explicit covers and rigid obstructions for simplicial complexity: from spheres to surfaces"*, arXiv:2611.33804 (2026).

Here $\mathrm{SC}_{\mathrm{strict}}(K) = \min k - 1$ denotes one less than the minimum number $k$ of contiguity domains covering the ordered Eilenberg–Zilber staircase product $K \times K$.

## Summary of Verified Results

| Surface triangulation $K$ | Prior bracket (arXiv:2611.33804) | Present repository | Status / certificate |
|---|---|---|---|
| 5-vertex Möbius band ($M_5$) | $\mathrm{SC}_{\mathrm{strict}} = 2$ | $\mathrm{SC}_{\mathrm{strict}} = 2$ | Explicit 3-domain cover (`results/cover_mobius_k3.json`); $k = 2$ infeasible |
| 7-vertex Császár torus ($T^2_7$) | $3 \le \mathrm{SC}_{\mathrm{strict}} \le 10$ | **$4 \le \mathrm{SC}_{\mathrm{strict}} \le 10$** | $k = 4$ unsatisfiable via 2 homotopic-yet-rigid cores (`results/drat/torus_k4.cnf`, DRAT + LRAT verified) |
| 6-vertex hemi-icosahedron ($\mathbb{RP}^2_6$) | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 5$ | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 5$ | Inclusion-minimal 9-vertex, 14-edge homotopic-yet-rigid 1-skeleton core (`results/rp2_1skel_rigid_core.json`); $k = 5$ open after 848 skeleton+swap cuts |
| 8-vertex Klein bottle ($K^2_8$, Cervone $24_2$) | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 9$ | $4 \le \mathrm{SC}_{\mathrm{strict}} \le 9$ | Product/obstruction counts reproduced; $k = 5$ open |

### Main Contributions

1. **Exact, chain-length-free contiguity-domain decider (`ccbfs.c`, `exact.py`, `skel.py`):**
   Contiguity classes of simplicial maps $D \to K$ coincide with connected components of the single-vertex-move graph $G(D, K)$, and Barmak–Minian strong collapse preserves contiguity classes with explicit chain lifting. Whenever every minimal non-face of $K$ has cardinality at most $3$ (satisfied by $M_5, \mathbb{RP}^2_6, T^2_7, K^2_8$), contiguity on $D$ is equivalent to contiguity on the two-flag completion $\mathrm{Flag}_2(D^{(2)})$ of its two-skeleton.
2. **Unsoundness of bounded-length lazy obstruction learning:**
   Explicit subcomplexes in $T^2_7 \times T^2_7$ ($5$ and $6$ facets) and $\mathbb{RP}^2_6 \times \mathbb{RP}^2_6$ ($6$, $9$, and $11$ facets) admit no contiguity chain of $\le 16$ (or $\le 32$) links—the collapsed $6$–$8$-vertex cores give solver-free multi-vertex distances $14$–$19$, and DRAT/LRAT proofs for a bounded-chain CNF on the uncollapsed subcomplexes (`results/bounded_chain/`, checked by `drat-trim`, `lrat-check`, and `cake_lpr`) certify $\mathrm{dist}_D > 16$ on the starred Table 1 rows and the $\mathbb{RP}^2_6$ 9-facet and $T^2_7$ 10-facet rows, and $\mathrm{dist}_D > 32$ on the $11$-facet $\mathbb{RP}^2_6$ row—yet are genuine contiguity domains joined by verified chains of $35$–$59$ links.
3. **Certified lower bound $\mathrm{SC}_{\mathrm{strict}}(T^2_7) \ge 4$:**
   Two exactly rigid subcomplexes $Z_1 = \{41, 158, 227, 247, 362\}$ and $Z_2 = \{40, 85, 175, 362\}$ pass the integral $H^1(T^2_7; \mathbb{Z}) \cong \mathbb{Z}^2$ coboundary test (so $|\pi_1|$ and $|\pi_2|$ are continuously homotopic on $T^2 = K(\mathbb{Z}^2, 1)$) and render the $17{,}836$-variable, $109{,}769$-clause formula `results/drat/torus_k4.cnf` unsatisfiable, verified by `drat-trim` and `lrat-check`.
4. **One-skeleton combinatorial rigidity on $\mathbb{RP}^2_6 \times \mathbb{RP}^2_6$:**
   The 9-vertex, 14-edge graph $G_9$ (`results/rp2_1skel_rigid_core.json`) has continuously homotopic projections (passing the $H^1(\mathbb{RP}^2_6; \mathbb{Z}_2)$ coboundary test), singleton first-projection contiguity class $[\pi_1|_{G_9}] = \{\pi_1|_{G_9}\}$ ($|[\pi_2|_{G_9}]| = 28{,}200$), and every 13-edge proper subgraph a contiguity domain.

## Fast Verification Gate

Requirements for the fast gate: Python $\ge 3.9$ (standard library only) and a C compiler (`cc` / Clang / GCC supporting `__int128`).

```sh
./scripts/gate.sh
```

In ~8 seconds, `./scripts/gate.sh` (`python3 test_certificates.py`) compiles `ccbfs.c` and deterministically checks:
- surface, staircase product, $\mathbb{Z}_2$-cocycle, self-map graph, minimal non-face ($\le 3$), zero-dominated-vertex, and product-automorphism invariants on $M_5, \mathbb{RP}^2_6, T^2_7, K^2_8$;
- the 3-domain Möbius cover (`verify_cover.py`) plus closed-failure rejection of 5 adversarial certificate mutations;
- collapsed C BFS, uncollapsed C BFS ($874{,}552$ and $1{,}047{,}420$ states), pure-Python BFS (`naive_bfs_check.py`) from both $\pi_1$ and $\pi_2$, and exact rational $H^1(T^2_7; \mathbb{Z})$ coboundary checks (`zwind.py`) on $Z_1, Z_2$;
- byte-identical regeneration of `results/drat/torus_k4.cnf` (SHA-256 `0b0a08b2...`) against `results/drat/SHA256SUMS` and validation of the committed `drat-trim` / `lrat-check` verification logs;
- all 11 bounded-$L$ unsoundness contiguity chains ($35$–$59$ links) and all 8 solver-free multi-vertex contiguity distances ($14$–$19$) and $|\mathrm{Simp}|$ cardinalities on collapsed subcomplexes;
- randomized equivalence of `skel.flag2_maximal` against brute-force $\mathrm{Flag}_2$, zero false positives on valid cover domains, $2$-skeleton rigidity across all $431$ learned $\mathbb{RP}^2_6$ cores, and rigidity ($|[\pi_1]| = 1$, $|[\pi_2]| = 28{,}200$), $\mathbb{Z}_2$-homotopy, and 14-edge minimality of $G_9 \subseteq (\mathbb{RP}^2_6 \times \mathbb{RP}^2_6)^{(1)}$.

## Regenerating Full Solver Runs and DRAT/LRAT Proofs

Optional full search/proof regeneration uses OR-Tools (`ortools` 9.15.6755), PySAT (`python-sat` 1.9.dev25 with CaDiCaL 1.5.3), `drat-trim`, and `lrat-check`:

```sh
python3 sc.py                                                        # surface and product counts
python3 verify_cover.py results/cover_mobius_k3.json                 # standalone cover verifier
python3 naive_bfs_check.py torus results/torus_k4_certificate_rigid_sets.json  # uncollapsed pure Python (~5 min)
python3 zwind.py torus results/torus_k4_certificate_rigid_sets.json  # stdlib integral H^1(Z) check
python3 cnf_cert.py torus 4 results/torus_k4_certificate_rigid_sets.json /tmp/torus_k4.cnf
python3 certify_outer.py torus 4 results/torus_k4_certificate_rigid_sets.json
python3 rp2_skeleton_analysis.py --check-1skel-caps --check-k5-sat   # Section 5 RP^2_6 skeleton analysis
```

The full `torus_k4.drat` (222 MB) and `torus_k4.lrat` (283 MB) proof files matching `results/drat/SHA256SUMS` are archived on Zenodo at [10.5281/zenodo.24735368](https://doi.org/10.5281/zenodo.24735368) (omitted from git due to size); to regenerate them locally from scratch, solve `results/drat/torus_k4.cnf` with CaDiCaL (`with_proof=True` in PySAT or standalone `cadical torus_k4.cnf torus_k4.drat`), run `drat-trim torus_k4.cnf torus_k4.drat -L torus_k4.lrat`, and check with `lrat-check torus_k4.cnf torus_k4.lrat`.

## Trusted Computing Base and Scope

- No part of this repository is formalized in a proof assistant (such as Lean or CakeML's `cake_lpr`).
- The lower bound $\mathrm{SC}_{\mathrm{strict}}(T^2_7) \ge 4$ trusts the mathematical reductions proved in [paper/simplicial_complexity_note.pdf](paper/simplicial_complexity_note.pdf), the 78-line encoder `cnf_cert.py`, the two independently checked BFS rigidity cores, and the unverified C checkers `drat-trim` and `lrat-check`.
- Exact values at $k \ge 5$ remain open for $\mathbb{RP}^2_6$ ($4 \le \mathrm{SC}_{\mathrm{strict}} \le 5$), $T^2_7$ ($4 \le \mathrm{SC}_{\mathrm{strict}} \le 10$), and $K^2_8$ ($4 \le \mathrm{SC}_{\mathrm{strict}} \le 9$).

## Citation and License

Cite via [CITATION.cff](CITATION.cff). Source code is licensed under Apache-2.0 ([LICENSE](LICENSE)); certificates, data, and manuscript files are licensed under CC BY 4.0 ([LICENSE-DATA](LICENSE-DATA)).

Code, verification scripts, and manuscript text were developed with AI assistance (Anthropic Claude and Google Gemini) and validated as documented in [paper/simplicial_complexity_note.pdf](paper/simplicial_complexity_note.pdf).

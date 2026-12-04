# Changelog

## v1.0.1 (unreleased, local)

Corrections from the post-release review of v1.0.0 (`reviews/post-release-review-v1.0.0.md`). No headline result changes; $\mathrm{SC}_{\mathrm{strict}}(T^2_7) \ge 4$ is unchanged.

### Added
- `results/bounded_chain/`: bounded-chain CNF encodings of "the uncollapsed generated subcomplex $D$ admits a contiguity chain of length $\le L$", with DRAT and LRAT unsatisfiability proofs (xz-compressed), checker logs, `SHA256SUMS`, the encoder `bounded_chain_cnf.py`, and the independent SAT-model checker `check_chain_model.py`.
  - $L = 16$, hence $\mathrm{dist}_D > 16$: the five starred Table 1 rows (torus $\{87,190,267,278,459\}$, $\{10,100,191,300,361,370\}$, $\{92,182,190,307,400,450\}$, $\{10,100,218,272,361,368\}$, $\{40,85,175,243,265,333,357,372\}$), the $\mathbb{RP}^2_6$ 9-facet row, and the $T^2_7$ 10-facet row.
  - $L = 32$, hence $\mathrm{dist}_D > 32$: the $11$-facet $\mathbb{RP}^2_6$ row $\{47,205,219,267,369,380,403,436,460,540,562\}$.
  - Every proof is checked by `drat-trim` (`s VERIFIED`), `lrat-check` (`c VERIFIED`), and `cake_lpr` (`s VERIFIED UNSAT`).
  - `sat_upper_bounds/`: checked SAT models at $L = 17$ showing $\mathrm{dist}_D = 17$ on each starred torus row.
- Gate suite 7 in `test_certificates.py`: checks the bounded-chain archive against `SHA256SUMS`, regenerates each CNF byte-for-byte, checks the committed checker logs, and re-verifies the $L = 17$ SAT models.

### Changed (manuscript)
- Table 1 footnote: the starred-row claim $\mathrm{dist}_D > 16$ no longer rests on unarchived CP-SAT runs; it now cites the archived DRAT/LRAT certificates, and adds $\mathrm{dist}_D > 32$ for the $11$-facet $\mathbb{RP}^2_6$ row and $\mathrm{dist}_D = 17$ for the starred torus rows.
- Paragraph after Table 1: the $11$-facet $\mathbb{RP}^2_6$ statement "has no chain of $\le 32$ links" now cites the $L = 32$ certificate.
- Product-facet ordering: now says the facet sets agree with Perez–Flores, but the index ordering is this note's own, and indices differ between the papers.
- González (2018) bibliography URL corrected from NYJM 24-15 to 24-16.
- Lemma 4: the list of geometric realizations now uses "and" instead of a comma between the two barred expressions.
- Trusted computing base: "CaDiCaL 1.5.3 [biere2024]" now reads "CaDiCaL 1.5.3 (described in [biere2024])", since that reference is the CaDiCaL 2.0 paper.
- Section 3: added one sentence crediting Perez–Flores' remark that bounded-length solver infeasibility says nothing about longer chains.
- Layout: `placeins` `\FloatBarrier` keeps Table 1 from floating above the end of Theorem 1.

### Unchanged
- The title-page author footnote is unchanged. No status footnote was added to the title.

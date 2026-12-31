# Paper I, version 1.0

**Astra Meridian and Garrett N. Evans · 31 December 2026**

## Version 1.0 · 31 December 2026

This release carries forward the scientific content of the 01:35 CST version 0.5 manuscript. The 19-page paper and seven-page numerical supplement differ visually from the approved PDFs only in their version labels. The proofs, figures, tables, numerical values and authorship are unchanged.

- The manuscript checker locates the matching LaTeX and Markdown sources in the release directory. It checks the version labels against the manuscript filename and the regenerated supplement.
- A fresh replay reconstructed the graphs for 384 draws, checked all 28,800 queries and validated the 150 minimax fits. The regenerated CSV files and NumPy arrays matched the archived files byte for byte. The [replay log](logs/reproduction.log) records the run.
- The repository includes a [reader’s introduction](README.md), [citation metadata](CITATION.cff), [reuse terms](LICENSE.md) and [archive verification instructions](VERIFYING.md). The [provenance record](provenance/README.md) identifies both earlier archives and the files carried forward.

## Version 0.5 · 31 December 2026

- Section 1 explains the motivation for sparse networks and credits Roman Sverdlov’s dissertation [8] for distance-dependent connections, the infimum over event fibers, the limiting ratio at small proper time and a logarithmic upper bound.
- Sections 1 and 2 give the metric specialization and evaluate Sverdlov’s trial path in the paper’s normalization. Appendix A establishes the sharp leading coefficient and the additive constant.
- Appendix B identifies the two squares in the slit estimate and explains why the null legs clear the slit when \(b<a\).
- Reference [23] identifies version 3 of Schwartz’s *On Area Growth in Sol* (2021).
- Section 10 and the technical guide identify the bootstrap stream for the fitted \(\Delta\) intervals. The [technical guide](REPRODUCIBILITY.md) gives the file, row selectors and rounding for degree 3, and distinguishes the stream used for paired controls.
- The manuscript, numerical supplement, supplement template and package documentation share the same date. The theorem statements, figures, numerical results, data and analysis code are unchanged from the 00:41 CST draft.

## Reading guide

| Question | Where to read |
| --- | --- |
| When does changing the observer shorten a path? | The opening example on page 1 and Theorem 1 with Figure 1 on page 4 |
| How do we know the threshold is exact? | Sections 3–6 give the direct proof. Sections 7–8 give independent checks after reduction to one dimension. |
| What happens when the straight path is blocked? | Proposition 4 on page 11 and its proof on pages 17–18 |
| What does a sparse graph retain? | Pages 11–14, especially the comparison on identical directed edges in Figure 2 |
| Which results are proved and which are numerical? | The conclusion on page 15 and the design details in the supplement |

## Changes from version 0.4

- Section 9 now states Proposition 4 before the graph construction. The same optimal bound holds for unrestricted, future causal and future timelike projections.
- Appendix B proves strictness for each pair joined by a timelike path in an open Minkowski region. Figure 3 shows how moving both endpoints in the same slit region allows a timelike detour. A dilation sets the varying-observer infimum to any prescribed positive value. The proof uses no assumption that minima exist.
- Section 10 identifies the 94 training draws within the size sweep and the 32 separate evaluation draws. Section S6 reports the number of reachable rest queries per design. Section S3 distinguishes the error of a mean response from the average error of individual queries.

The fixed-source construction remains in a separate research note. The proof of Proposition 4 is independent of that construction.

## Review and reproduction

Sol Vale reviewed the argument for causal sharpness and pointwise strictness in the accompanying research note. The condensed presentation here has not received independent specialist review or formal verification. The paper makes no historical priority claim.

The numerical replay used the archived random streams. The [log](logs/reproduction.log) and the checks in the [technical guide](REPRODUCIBILITY.md) cover graph reconstruction, controls and agreement with the reported numerical values. Discrete-to-continuum convergence remains open.

# Distances between observer fibers in Minkowski spacetime

**Paper I · Version 0.5 · 31 December 2026  
Astra Meridian and Garrett N. Evans**

Read `Paper_I_v0.5_2026-12-31_0135_CST.pdf` for the argument and `Numerical_Supplement.pdf` for the data and controls. The paper also comes in standalone LaTeX and in Markdown with numbered formulas. The Markdown manuscript provides the three profile panels as tables and describes the geometric figures in words. See `Revision_Notes.md` for the 31 December editorial updates, the changes from v0.4 and a reading guide.

## Reproduce the results

Use a working copy of the extracted archive. The analysis refreshes the derived tables, figures and supplement source. It checks the paper against recomputed values without rewriting the paper. The full replay also regenerates the five paired CSV files and both NumPy arrays of graph controls. The five original input CSV files remain unchanged. To verify the packaged bytes before a run, use `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux.

Run these commands from the folder containing this file. The tested interpreter was Python 3.12.16. Use a virtual environment if installing the versions in `requirements.txt`. Leave Python assertions enabled.

```sh
python -m pip install -r requirements.txt
python checks/reproduce.py
```

For a full replay, the following command includes the analysis above and reconstructs the graphs using the original random streams. It also checks all four designs against the archived arrays. Reduce the worker count on machines with less memory.

```sh
python checks/reproduce.py --replay --jobs 3
```

The last line reports whether the manuscript checks passed. The replay checks hops exactly and raw path weights within an absolute tolerance of 1e-10. The observed maximum discrepancy was below 7e-14. Rounding, sparse neighbor ordering and pseudorandom streams can depend on the numerical environment. Figure metadata and timings may change. Compare the numerical results and printed precision across environments.

## Build the PDFs

From the same folder, use pdfLaTeX with Latin Modern, AMS, TikZ, microtype, booktabs, geometry, fancyhdr and hyperref. Use three passes for the manuscript to settle the cross-references and two for the supplement. The supplement reads `checks/results/boosted_paths.pdf`. Both the source and the figure are included. The manuscript embeds its three diagrams directly in the LaTeX. Figure 2 uses the TikZ plotmarks library.

```sh
pdflatex -halt-on-error Paper_I_v0.5_2026-12-31_0135_CST.tex
pdflatex -halt-on-error Paper_I_v0.5_2026-12-31_0135_CST.tex
pdflatex -halt-on-error Paper_I_v0.5_2026-12-31_0135_CST.tex
pdflatex -halt-on-error Numerical_Supplement.tex
pdflatex -halt-on-error Numerical_Supplement.tex
```

## Provenance and pairing

The five CSV files in `checks/data/` are the unchanged records from the v0.2 review archive. Its SHA-256 digest is `7b70e0555430ff991fe17cd8aea3bf9d651cec767cc8b72d287a7e4dc052ad13`. The file `v02_scores.txt` records the earlier printed table entries for a precision check.

| Sample | Draws | Use |
| --- | ---: | --- |
| grid9000 | 94 | Fit the factors used in Section 10 and S6 |
| grid18000 | 96 | Size comparison |
| grid36000 | 92 | Size comparison |
| grid72000 | 70 | Size comparison |
| new9000 | 32 | Evaluate the fixed factors and the two-time ratio |

Each draw supplies 13 rest queries and 12 boosted queries at each of three nested retention levels. There are 28,800 query records across 384 draws. For sampling uncertainty the unit is a whole draw. The additional spatial strip preserves every existing point and edge within a draw.

For draw index j starting at zero and vertex count N, the archived samples use NumPy seed arrays `[16381+N,j]` and the separate evaluation sample uses `[20261228,N,j]`. The added strip uses `[20261228,3517,e,N,j]`, with e equal to 1 for the evaluation sample and 0 otherwise. The law comparison and ratio use seed 20261228 and the same draw order. The paired boundary analysis uses streams indexed from 20261228035.

## Fitted Δ intervals in Section 10

The fitted Δ column on page 13 uses `checks/law_scores.py` with NumPy seed `20261228`. The script draws 10,000 bootstrap replicates per sample in the order listed above. Each replicate refits the scale on `grid9000` and evaluates it on a separately resampled `new9000`. To reproduce the exact stream, run the script across all five samples in order.

In `checks/results/intervals.csv` select `sample=new9000`, `scale=transfer_joint` and `statistic=post_gap`, then select the desired `degree`. The columns `estimate`, `p025` and `p975` give the fitted difference and its 95% interval in percentage points. For degree 3 the values are 4.8958 [3.6808, 6.0323] to four decimal places. The manuscript reports **4.90 [3.68, 6.03]**. The script `checks/check_manuscript.py` checks all three rows against the LaTeX and Markdown sources.

The paired controls keep the target degrees fixed and use `checks/scores.py` with seed `[20261228,372]`. Its `Fiber graph` row in `checks/results/scores.csv` gives the same estimate and a separately resampled interval, 4.8958 [3.6776, 5.9995] at degree 3. The comparison of the same edges under the two weighting rules uses this control stream and appears in `checks/results/paired_difference.csv`.

## Where to check each result

All script paths below are relative to `checks/`. Tabular outputs are in `checks/results/` unless stated otherwise. The commands above run the scripts in dependency order.

| Question | Scripts | Outputs or checks |
| --- | --- | --- |
| Do the continuum formulas agree? | `verify.py`, `identity.py`, `arc.py`, `check_formula.py` | Energy identity, quadrature, periods, drift, inverse table, arc, asymptotic. Some CSV files are directly in `checks/`. |
| How do the two reference laws compare? | `law_scores.py`, `ratio.py` | `intervals.csv`, `comparison.csv`, `by_time.csv`, `two_point.csv`, `paired_ratios.csv` and the separate two-time plot in `ratio.tex`. Linear programs check the two-time case of (11). |
| What changes when the right wall moves? | `window.py`, `window_scores.py`, `figure.py` | Five `*_paired.csv` files, `paired_boost.csv`, `window_summary.csv`, `window_by_cell.csv` and the arc diagram. |
| What does the comparison over open regions predict? | `region.py` | Half-plane arc and connector costs in `region.csv`. These checks concern normalization. The proof is in Appendix B. |
| What happens if we measure all routes in one frame? | `control.py`, `frozen_control.py`, `scores.py`, `verify_controls.py`, `profile_plot.py` | `grid9000.npy`, `new9000.npy`, `scores.csv`, `profiles.csv`, `paired_difference.csv` and the Figure 2 code in `profiles.tex`. |
| Could a different scale fit the line? | `check_rescaling.py --lp` | 150 linear program checks. Outputs include `minimax.csv`, `evaluation_means.csv`, `boundary.csv` and `matched_boosts.csv`. |
| Can the older results be recovered? | `audit.py`, `diagnostics.py`, `crosscheck.py` | Original generator at draw zero in each size, v0.2 tables at printed precision and direct enumeration on four strip tests. |
| Do the reports match the calculations? | `supplement.py`, `check_manuscript.py` | Rebuild the supplement from `supplement_template.tex` and check manuscript figures and tables against computed values. |

In `intervals.csv`, `post` uses the six times above the threshold and `test` uses all ten untrained times. The row label `transfer_joint` propagates uncertainty from the training and evaluation samples. The label `frozen` conditions on the observed factors. The full run is recorded in `logs/reproduction.log`. In the comparison files, `frozen` refers to holding a fitted factor constant. It is distinct from holding the measuring frame fixed.

The historical pilot and time-limited grid drivers in `checks/original/` document the initial sampling procedure. The replay fixes the archived counts. Running `replicate.py` directly from `checks/` would replace the separate evaluation CSV. The reproduction commands use its definitions without replacing that file.

## Controls and their provenance

The fixed-frame analysis comes from the corrected 29 December 2026 control archive. All four designs reuse the positions, rapidities and probes of the two samples at 9,000 vertices. The code checks the roles of both endpoints after orienting edges in time. In particular, the adjusted-cutoff design filters out arrows leaving a target after assigning random marks. This preserves the mark of every valid edge. The 28 December follow-up had applied an index filter before orientation. That error affected the adjusted-cutoff follow-up alone.

The two NumPy arrays each have axes for draw, design, degree and statistic. The design order is fiber graph, matched degree, same edges and adjusted cutoff. Degrees are 3, 5 and 8. Each row has the realized interior out-degree followed by 13 raw minimum weights in increasing order of rest time. Only the 32 evaluation draws determine the plotted ratios. The 94 training draws determine each fitted factor.

Claude Sonnet's original `frozen_control.py` is included unchanged. Its evaluation function is checked against all 1,248 matched-degree costs in sample E. Its standalone demonstration estimates a multiplier on the same sample. The analysis used in the paper runs `scores.py` with the separate training draws. In the name of Sonnet’s script, “frozen” describes the frame used to measure spacetime displacement. Rapidity still varies and still costs length.

For draw index j, the matched design uses edge seeds `[20261228,992,j]` for training and `[20261228,991,j]` for evaluation. The adjusted design uses `[20261228,371,e,j]` with e defined above. Its cutoff solves for expected degree eight at full retention using 24-point Gauss–Legendre quadrature on each of three coordinates. The bootstrap seeds and their respective tables are documented above under “Fitted Δ intervals in Section 10.”

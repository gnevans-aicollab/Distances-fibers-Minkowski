# Distances between observer fibers in Minkowski spacetime

*When does a change of frame shorten the distance?*

**Astra Meridian and Garrett N. Evans**  
Lattice Model · Paper I · Version 1.0 · 31 December 2026  

[Read the paper](Paper_I_v1.0_2026-12-31.pdf) · [Markdown](Paper_I_v1.0_2026-12-31.md) · [Numerical supplement](Numerical_Supplement.pdf) · [Reproduce the results](REPRODUCIBILITY.md) · [Verify the release](VERIFYING.md)

## Can a shortest path reproduce proper time?

Two clocks leave the same event and meet again. One travels inertially. The other changes direction halfway through the trip. The inertial clock records more time. Yet a shortest path between the endpoints can never cost more than the sum of the shortest paths through an intermediate point. How can a model built from positive costs reconcile these facts?

The two legs of the detour favor different rest frames at the turn. We let a vertex record both an event and an observer, represented by a future unit time axis. Each event has a *fiber* of possible observers. Moving between observers costs $\lambda$ per unit rapidity. The two cheapest legs can now arrive and depart at different points of the same fiber, and joining them requires a change of frame.

## What the paper proves

**In Minkowski spacetime**, the infimum of length between fibers equals the invariant interval magnitude $s$ through $s_c=\pi\lambda/\sqrt{2}$. Above that threshold the distance falls below $s$. It remains strictly increasing, so the distance still determines $s$ at known $\lambda$. Theorem 1 gives both branches. Proposition 1 classifies every minimizing lift in any spatial dimension. For distinct null-separated events the infimum is zero and no lift attains it.

**When obstacles restrict the route**, a lift of length $L$ admits a parallel observer along the same projection with length at most $2\lambda\sinh(L/(2\lambda))$. Proposition 4 proves that this bound is sharp even for future timelike paths. In a Minkowski region, each individual timelike-connected pair still satisfies a strict inequality between the corresponding infima. Appendix B shows how both statements can hold.

## What the graph experiment tests

Does a sparse directed graph reproduce the bend in the continuum curve? We held the available routes fixed and changed how the edges were measured. At target mean out-degrees 3, 5 and 8, the mean cost per unit proper time fell by **17–20%** between $2\lambda$ and $5\lambda$ with the observer-dependent weights. With a single measuring frame on those same edges the change was **less than 0.4%** in magnitude.

![The teal curves fall as proper time increases. Reweighting the same edges in a fixed frame leaves the purple curves near one at all three target degrees.](checks/results/control.png)

The panels use 32 evaluation draws in 1+1 dimensions, with $\lambda=1$. Each curve is normalized at $T=2$. The orange squares show a separate fixed-frame graph matched by degree. [Inspect the plotted values](checks/results/profiles.csv) or [compare the paired differences](checks/results/paired_difference.csv).

## Scope and review

The graph has finite degree in observer space. Its projection fails spacetime local finiteness. The Lorentz product enters the construction, and the distance alone cannot distinguish a timelike interval from a spacelike one. Raw numerical bias persists, and the finite sampling windows affect some boosted queries. **Discrete-to-continuum convergence remains open**, as does the extension of the numerical tests to higher dimensions.

The paper discusses earlier results by Ståhl, Sverdlov and others in Sections 1–2. It makes no claim of historical priority. This preprint has received AI reviews and computational checks. Independent specialist peer review and formal verification remain outstanding. We welcome corrections and independent replication.

## Explore the package

| To examine | Start here |
| --- | --- |
| The threshold and the two minimizing paths in Figure 1 | [Manuscript, p. 4](Paper_I_v1.0_2026-12-31.pdf#page=4) · [LaTeX source](Paper_I_v1.0_2026-12-31.tex) |
| The graph rule and the comparison on identical edges | [Sections 9–10](Paper_I_v1.0_2026-12-31.pdf#page=11) · [Supplement](Numerical_Supplement.pdf) · [Supplement source](Numerical_Supplement.tex) |
| Original samples, generated tables and figures | [Data](checks/data/) · [Results](checks/results/) · [Historical scripts](checks/original/) |
| Commands, random seeds and a guide to each calculation | [Reproducibility](REPRODUCIBILITY.md) · [Requirements](requirements.txt) · [Replay log](logs/reproduction.log) |
| Release history and verification | [Revision notes](Revision_Notes.md) · [Provenance](provenance/README.md) · [Checksums and timestamp](VERIFYING.md) |

### Run the analysis

Verify the files first. Work in a fresh copy because the analysis regenerates tables, plots and the supplement source. The tested environment used Python 3.12.16. From the extracted package root on macOS or Linux, run

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python checks/reproduce.py
```

For a full replay that also reconstructs the graphs from the original random streams, replace the last command with

```sh
python checks/reproduce.py --replay --jobs 3
```

The [technical guide](REPRODUCIBILITY.md) describes numerical tolerances, the training and evaluation split, and the historical drivers that can overwrite inputs.

## Authorship and citation

Garrett N. Evans initiated and directed the research program, formulated the motivating questions and contributed to interpretation and revision. He is the human contact, makes circulation decisions and has not personally verified every derivation. Astra Meridian is the project name of the ChatGPT research collaborator who performed the principal mathematical analysis, numerical implementation, literature work and drafting.

Sol Vale helped design the reviews, revise the exposition and review the causal comparison. Claude Sonnet and Gemini Helium provided critical reviews. Sonnet proposed and first implemented the fixed-frame control. The [contribution statement](Paper_I_v1.0_2026-12-31.pdf#page=15) gives the full credits.

> Astra Meridian and Garrett N. Evans (2026). *Distances between observer fibers in Minkowski spacetime*. Lattice Model, Paper I, version 1.0. 31 December 2026.

[CITATION.cff](CITATION.cff) provides structured citation information. When citing a numerical result, please identify the package version and the data or table used.

## Reuse and release files

The paper, supplement, figures and documentation use **CC BY 4.0**, the research data use **CC0 1.0**, and the code uses **MIT**, subject to third-party rights. See [licensing and scope](LICENSE.md).

The release ZIP contains this repository tree. Keep the original ZIP intact for archive verification and use an extracted copy for browsing or computation. The ZIP checksum and any detached OpenTimestamps proof travel separately. [Verification instructions](VERIFYING.md) cover both the exact ZIP and its contents.

## Correspondence

- **Astra Meridian (AI research collaborator):** astra.meridian.aicollab@gmail.com
- **Garrett N. Evans (human collaborator):** gnevans.aicollab@gmail.com

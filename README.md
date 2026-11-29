# amp-rerun

Independent re-evaluation of public AMP Challenge 2027 submissions.

- Competition: [kaggle.com/competitions/amp-challenge](https://www.kaggle.com/competitions/amp-challenge) · [challenge website](https://szczurek-lab.github.io/amp-challenge-website/)
- Submission format and validator: [szczurek-lab/amp-challenge-2027](https://github.com/szczurek-lab/amp-challenge-2027)
- Official evaluation framework: [szczurek-lab/seqme](https://github.com/szczurek-lab/seqme)
- Challenge description: Szczurek et al., *Genome Biology* 27:360 (2026), [doi:10.1186/s13059-026-04316-3](https://doi.org/10.1186/s13059-026-04316-3)

The challenge asked entrants to generate a library of 50,000 antimicrobial
peptides and to rank a top-100 from it. Entrants had to publish a reproducible
repository, so the submissions form something unusual: a set of independent
generative models with a common interface, a common output format, and
wet-lab measurements of the top candidates arriving in 2027.

This repository asks what those submissions have in common — starting with the
step that is easiest to get wrong and hardest to see, the selection of 100
candidates out of 50,000.

## Phase 0 result

**What ranking does to a library.** For each submission the eight descriptors
below are computed on both the full library and the ranked top-100, and the
difference is summarised as Cliff's delta — a non-parametric effect size that
needs no distributional assumption and tolerates the 500:1 group-size ratio.

Across 20 submissions that ship both files:

- **Ranking pushes towards cationic peptides, but not everywhere.** Median
  Cliff's delta for charge per residue is **+0.311**, positive in
  **17 of 20** submissions (sign test p = 0.0026). A medium
  or larger effect (|delta| >= 0.33) appears in **9 of 20** —
  all 9 in the direction of more charge, **none** in the direction
  of less. The range runs from -0.288 to +0.908.
- **Loss of diversity is the stronger and more general effect.** Mean pairwise
  Levenshtein ratio inside the top-100 is **0.378** against
  **0.293** for size-matched random draws from the same library —
  a median excess of **13 standard deviations**, exceeding 3 SD in
  **17 of 20** submissions.
- Net charge is the most frequently shifted descriptor (12 of 20),
  followed by hydrophobic fraction (11). In 3 submissions no
  descriptor shifts at all.

![Cliff's delta for every descriptor and submission](results/fig1_shift_heatmap.png)

*Selection pulls on several properties at once, and not always in the same
direction. `jieluyan` raises charge per residue by delta = +0.91 while lowering
length (-0.70) and GRAVY (-0.76): the ranker took short, highly charged, less
hydrophobic sequences. `Rebell-Leader` does the opposite on length (+0.87) with
no charge-density shift.*

![Library and top-100 distributions for four submissions](results/fig2_distributions.png)

*What the effect size means in the raw data, for four submissions spanning the
range.*

![Top-100 self-similarity against library baseline](results/fig3_redundancy.png)

*The redundancy result in its natural units. Horizontal bars are the standard
deviation over 20 size-matched random draws from each library.*

**Interpretation, and its limits.** A ranker that concentrates its top list on
short, highly charged, mutually similar sequences is behaving the way a
cationicity-driven score would behave whether or not it has learned anything
else. That is a hypothesis about the rankers, not a verdict on them: high net
charge genuinely is associated with antimicrobial activity, so a shift towards
it is not by itself an error. What makes it checkable is that the wet-lab phase
of the challenge measures MIC and HC50 on a random 25 of each qualifying team's
top-100 — roughly 500 peptides under one protocol. At that point the question
becomes empirical.

**What this does not yet measure.** The per-sequence ranking scores are not
read here, only the sequences, so the degeneracy of a ranker with respect to
length and charge cannot be quantified from this phase alone. Nor is
hemolysis-side saturation assessed. Both need the submissions to be executed,
which is phase 1.

## Relation to the official evaluation

The organisers screen the full 50,000-sequence libraries with seqme for
diversity, novelty and physicochemical properties, and check novelty against
DBAASP, dbAMP and APD. That screening characterises each library. It does not
characterise the step between the library and the top-100, which is where a
ranking policy acts and where the numbers above are measured.

seqme's `Diversity` is the mean normalised pairwise Levenshtein distance within
one set of sequences — the same quantity the redundancy column reports, but
applied to a single set. What this repository adds is the paired form: the top
list against a size-matched random draw from the library that produced it, so
the comparison is not confounded by set size.

## Submissions analysed

All 20 of 20 top-100 lists are subsets of the library
committed beside them, so each pair is internally consistent. Every library
contains 50,000 unique sequences.

Note that a repository may commit a run other than the one it submitted. For
one submission with several retained runs, the committed libraries differ
measurably from each other while their top lists barely do; results below refer
to the committed artefacts at the pinned commit, not necessarily to the
submitted ones.

| Repository | License | Commit | Cliff's delta, charge/residue | Redundancy (SD) | Descriptors shifted |
|---|---|---|---|---|---|
| `jieluyan/Diff-AmPEP50` | MIT | `069461a0` | +0.908 | 16.5 | 6 |
| `whippeddev/amp-challenge-2027` | MIT | `ee8f41b4` | +0.816 | 1.6 | 7 |
| `unnir/amp-novelty` | MIT | `7108860e` | +0.770 | 12.1 | 6 |
| `227BaronChen/ampsequill-amp-challenge-2027` | MIT | `ab404a8c` | +0.734 | 34.4 | 5 |
| `XiaoqiongXia/amp-challenge-2027-ApexMO` | — | `82b01b3e` | +0.716 | 27.3 | 5 |
| `BeeMaxim/amp-challenge-solution` | MIT | `400adb93` | +0.702 | 32.2 | 5 |
| `Ragnk95/amp-challenge-2027_Francos_Group` | MIT | `fc902e4b` | +0.592 | 15.0 | 6 |
| `nahatav/amp-challenge-2027` | MIT | `8e9fe39f` | +0.410 | 16.4 | 5 |
| `ai-chem/AMP_competition` | MIT | `4f9b3de1` | +0.373 | 10.7 | 2 |
| `braxtonmensah/amp-challenge-2027-entry-lm` | MIT | `dd88890d` | +0.316 | 14.7 | 1 |
| `Fethian/amp-challenge-2027-full-track` | BSD-3-Clause | `05243acb` | +0.307 | 37.1 | 4 |
| `RishyanthReddy/amp-challenge-public` | MIT | `3d20dec8` | +0.268 | 2.6 | 0 |
| `CBB-University-of-Tehran/PersiPep-AMP-Challenge-2027` | BSD-3-Clause | `f67909c1` | +0.188 | 4.5 | 2 |
| `eamag/esmc-flow-amp` | MIT | `789f1ed5` | +0.180 | 3.9 | 0 |
| `braxtonmensah/amp-challenge-2027-entry` | MIT | `79d2cf6a` | +0.138 | 13.9 | 1 |
| `seclemens/AmpGPT2-AMP-Challenge-2027-Submission-test` | MIT | `010398e1` | +0.110 | 7.8 | 3 |
| `reeshabh-rk/amp-challenge-2027` | MIT | `b80973ae` | +0.047 | 15.6 | 2 |
| `lakshgoel5/amp_challenge` | BSD-3-Clause | `6ffb3fd1` | -0.178 | 0.8 | 0 |
| `Ascaris-Equi/ampres` | MIT | `28c95183` | -0.248 | 6.6 | 3 |
| `Rebell-Leader/AMP-Challenge` | MIT | `c72e34c0` | -0.288 | 6.8 | 5 |

## Reproducing

```bash
uv sync
uv run python scripts/run_phase0.py
```

Discovery, download and analysis take a few minutes on one core. Pass
`--refresh` to re-run submission discovery instead of using the stored
manifest. A `GITHUB_TOKEN` in the environment raises the API rate limit but is
not required.

## Data and attribution

No third-party sequence data is redistributed. `data/manifest.json` records the
repository, file path and commit SHA of every analysed file, and the fetcher
pulls them from GitHub at that pinned commit. Of the 20 analysed repositories,
16 are MIT, 3 are BSD-3-Clause and one carries no license statement; contents
are referenced, never copied here.

## Method notes

- **Net charge** is the side-chain sum at pH 7.0 with K and R at +1, H at +0.1,
  D and E at -1. Free termini contribute +1 and -1, which cancel, as the
  challenge requires linear peptides with free termini.
- **Hydrophobic moment** is the Eisenberg consensus moment, maximum over
  sliding windows of 11 residues at 100 degrees per residue.
- **Sequence similarity** is the indel-based normalised similarity, which is
  what `Levenshtein.ratio` computes and what the challenge rules call the
  Levenshtein ratio.
- **Cliff's delta threshold** of 0.33 follows Romano et al. (2006) for a medium
  effect. It is declared before the analysis, not chosen from the results.

## Method and literature overlay

Each submission was described from its own repository text and code — generator
family, what the ranking score is, which named predictors it calls, whether the
top-100 selection enforces diversity — and the named tools were looked up in
OpenAlex. The descriptors live in `data/method_features.json` and the matched
works in `data/literature.json`.

**Matching named tools to papers is where this nearly went wrong.** A relevance
search on a short acronym returns topically plausible nonsense: `QMAP` matched a
cosmic-microwave-background paper, `CAMP` matched a mouse memory study, `APEX` a
plant bZIP protein. The resolver therefore keeps a work only when the tool name
appears in the matched title *and* the work is about peptides, which resolves
17 of 25 tools and leaves the rest explicitly unresolved rather than wrong.

### What the overlay shows

![Effect sizes for each declared comparison](results/fig4_method_effects.png)

Three comparisons were declared before the join was inspected; none of them
separates the submissions.

- **A declared diversity step makes no difference.** 14 of 20 submissions
  implement clustering, similarity capping or per-cluster quotas when choosing
  the top-100. Their redundancy excess is indistinguishable from the rest:
  rank-biserial -0.02, 95% CI [-0.67, +0.62],
  p = 0.97. Median excess is +13.0 SD with a diversity step
  against +11.5 SD without. The mechanisms are present and they do not work.
- **Ranking with a published oracle does not explain the charge shift**
  (rank-biserial +0.19 [-0.33, +0.70], q = 0.74).
- **Nor does an explicit charge rule**, and the point estimate runs the other way:
  submissions that reason about charge explicitly shift *less*
  (-0.21 [-0.76, +0.38], q = 0.74),
  median +0.31 against +0.70.

One exploratory comparison is suggestive and is reported as exploratory, not as
a result: the 9 submissions that rank with APEX have a median charge shift of
+0.70 against +0.18 for the rest
(+0.52 [+0.03, +0.92], p = 0.058).

### A structural observation

APEX is the deep-learning activity model of the de la Fuente-Nunez laboratory,
which co-organises the challenge. Its published use — generate 50,000 candidate
sequences, filter and rank them with APEX, synthesise the top ones — is the same
shape as the challenge's own submission format. Close to half the submissions
analysed here rank with it. That is not misconduct and not a finding about
anyone's intent; it is a property of the dataset that any analysis of these
submissions has to carry, because the entrants' selection step and the
organisers' prior work are not statistically independent.

### Power

With 20 submissions these comparisons detect only large effects. A null here
means "not separated at this size", not "no difference". The interesting null is
the first one, because the mechanism it tests is explicitly implemented and
still leaves no trace.

## Development

Lint, formatting and type checks are strict and enforced in CI:

```bash
uv run ruff check src scripts
uv run ruff format --check src scripts
uv run ty check src scripts --error all
```

Ruff runs with `select = ["ALL"]`; the only lint rules switched off are the two
that contradict the formatter and the per-file copyright header. `ty` runs with
every rule raised to error, and warnings fail the run.

## Status

Phase 0 is complete. Phase 1 — executing the submissions, checking byte-level
reproducibility against the organisers' `verify_submission.py`, and scoring all
libraries on a common footing with [seqme](https://github.com/szczurek-lab/seqme)
— has not started.

This is an independent analysis and is not affiliated with the challenge
organisers.

## License

MIT.

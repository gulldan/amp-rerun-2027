# amp-rerun

Independent re-evaluation of public AMP Challenge 2027 submissions.

- Competition: [kaggle.com/competitions/amp-challenge](https://www.kaggle.com/competitions/amp-challenge) · [challenge website](https://szczurek-lab.github.io/amp-challenge-website/)
- Submission format and validator: [szczurek-lab/amp-challenge-2027](https://github.com/szczurek-lab/amp-challenge-2027)
- Official evaluation framework: [szczurek-lab/seqme](https://github.com/szczurek-lab/seqme)
- Challenge description: Szczurek et al., *Genome Biology* 27:360 (2026), [doi:10.1186/s13059-026-04316-3](https://doi.org/10.1186/s13059-026-04316-3)

The challenge asked entrants to generate a library of 50,000 antimicrobial
peptides and to rank a top-100 from it. Entrants had to publish a reproducible
repository, so the submissions form something unusual: independent generative
models with a common interface, a common output format, and wet-lab
measurements of the top candidates arriving in 2027.

This repository asks what those submissions have in common — starting with the
step that is easiest to get wrong and hardest to see, the selection of 100
candidates out of 50,000.

## The cohort, and how it was assembled

Searching GitHub for the challenge phrase finds 43 repositories carrying both
`generate.py` and `uv.lock`. Three of those belong to the organisers (the
submission template and two starter kits), leaving **40 entrant repositories**; two of
them, `ashi198/silo-amp-design` and `grimmlab/silo-amp-design`, are the same
project under two accounts, sharing 90% of their blobs.

That search is not a census. Cross-checking against the competition's writeups
turned up ten further submission repositories that never use the phrase, three
of which ship the files needed here. The search criterion was also too strict:
requiring both `generate.py` and `uv.lock` excludes real submissions that have
only one. **Treat the corpus as a convenience sample, not the field.**

**23 submissions** commit both a 50,000-sequence library and a ranked top-100 and are
analysed below (18 MIT, 3 BSD-3-Clause, 2 without a usable licence statement).
All 23 top lists are subsets of the library committed beside them, and every
library holds 50,000 unique sequences.

A repository may commit a run other than the one it submitted. One submission
retains three runs whose libraries differ measurably while their top lists
barely do, so results below describe the committed artefacts at the pinned
commit, not necessarily the submitted ones.

## What ranking does to a library

Eight descriptors are computed on the full library and on the ranked top-100,
and the difference is summarised as Cliff's delta — a non-parametric effect
size that needs no distributional assumption and tolerates the 500:1
group-size ratio.

- **Ranking pushes towards cationic peptides, but not everywhere.** Median
  Cliff's delta for charge per residue is **+0.268**, positive in **17 of 23**
  submissions (sign test p = 0.035). A medium or larger effect appears in
  10 of 23, 9 of them towards more charge.
- **Loss of diversity is the stronger and more general effect.** Mean pairwise
  Levenshtein ratio inside the top-100 is **0.381** against **0.296** for
  size-matched random draws from the same library — a median excess of
  **12 standard deviations**. All 23 top lists are more redundant than their
  own library; 19 exceed three standard deviations.
- Net charge and hydrophobic fraction are the most frequently shifted
  descriptors (13 and 13 of 23). In 3 submissions no descriptor shifts at all.

![Cliff's delta for every descriptor and submission](results/fig1_shift_heatmap.png)

Selection pulls on several properties at once and not always in the same
direction: one submission raises charge per residue while lowering length and
GRAVY, another does the opposite on length with no charge-density shift.

![Library and top-100 distributions](results/fig2_distributions.png)

![Top-100 self-similarity against library baseline](results/fig3_redundancy.png)

**Interpretation, and its limits.** High net charge genuinely is associated with
antimicrobial activity, so a shift towards it is not by itself an error. What
makes it checkable is that the wet-lab phase measures MIC and HC50 on a random
25 of each qualifying team's top-100 — roughly 500 peptides under one protocol.

**What this does not measure.** The per-sequence ranking scores are not read
here, only the sequences, so the degeneracy of a ranker with respect to length
and charge cannot be quantified from this phase. That needs the submissions to
be executed, which is phase 1.

## Relation to the official evaluation

The organisers screen the full 50,000-sequence libraries with seqme for
diversity, novelty and physicochemical properties. That characterises each
library. It does not characterise the step between the library and the top-100,
which is where a ranking policy acts and where the numbers above are measured.

seqme's `Diversity` is the mean normalised pairwise Levenshtein distance within
one set — the same quantity as the redundancy column, applied to a single set.
What this repository adds is the paired form: the top list against a
size-matched random draw from the library that produced it.

**The published phase 1 scores do not test the result above.** The organisers'
leaderboard is now public: one Aggregation Score per submission, computed on the
50,000-sequence library, with the top 20 advancing to the wet lab. The quantity
measured here is the library-to-top-100 step, which that score barely sees.

Placing this cohort on that leaderboard is harder than it looks. Of the 20
published places, 14 writeups can be matched to a repository and 6 to none. Of
the 23 submissions analysed here, **5 carry a firm, unique match** (ranks 1, 2,
10, 15, 20), 3 more are matched to a ranked writeup only at lower confidence, 6
are matched only to writeups outside the top 20, and 9 have no writeup at all.
Admitting the weaker matches raises the placed count to 8, but two of those
repositories then claim two places each, so at least one of those matches is
wrong. The map is loose in general: 7 of the 23 are matched to more than one
writeup, one of them to seven. The map is `data/writeup_repo_map.json`; the ranks
are `data/phase1_leaderboard.json`, transcribed from the organisers' comment on
each ranked writeup because the leaderboard table itself is rendered
client-side.

On the 5 firmly placed submissions no phase-0 quantity tracks the rank. Six
quantities give Spearman rho from -0.90 to +0.70; the one nominal p below 0.05
(top-100 redundancy, rho = -0.90, p = 0.04) is one of six tests, falls to
rho = -0.43 when the weaker matches are admitted, and is contradicted by the raw
self-similarity of the same top lists pointing the other way (rho = +0.70).
Splitting the 14 matched submissions by top-20 membership separates nothing
(|rank-biserial| <= 0.50, all p >= 0.14). At this size that is an underpowered
null, not evidence either way. The wet-lab phase, which measures MIC and HC50 on
the top-100 lists themselves, is the test.

## Does the 80% identity cap explain the redundancy?

The rules cap every top-100 candidate at 80% Levenshtein ratio against the
reference set of known antibacterial peptides, and a candidate over the cap is
replaced by the next valid one. That is an alternative explanation for redundant
top lists: strike out whatever looks like a known AMP, promote the next
candidate, and the promoted one is often a near relative of the one above it.

Measured against the reference set (23 submissions, 39,448 reference peptides):

- **Pressure against the cap does not explain redundancy.** The share of a top
  list in the 0.70-0.80 band ranges from 0.00 to 0.80 and tracks redundancy only
  weakly (Spearman +0.30, 95% CI [-0.09, +0.59], q = 0.22).
- **What tracks redundancy is the direction of travel.** Submissions whose
  top-100 sits closer to known AMPs than their own library does are the ones
  whose top-100 is most redundant: Spearman +0.62,
  95% CI [+0.24, +0.82], q = 0.006 over four correlations.

![Movement toward the reference set against redundancy](results/fig5_reference_pull.png)

So the cap is not the mechanism. If it were, redundancy would rise as top lists
are pushed *away* from the reference; instead it rises as they are pulled
*toward* it. These four correlations were formulated after the first result was
in hand and are exploratory.

## Compliance with the identity cap

Under the metric the rules name — Levenshtein ratio against the reference set —
**22 of 23 submissions comply**, with no candidate over the cap. One submission has
88 of its 100 candidates above it, at a median of 0.92.

That submission is unusually well documented, which is the only reason the cause
is visible. It defines identity as the longest common contiguous substring
divided by the length of the shorter sequence, screens with a prefilter that
only compares references within a factor of two in length, and reports a maximum
identity of 0.800. Both numbers reproduce exactly here. Two things follow:

1. The definition is not the one the rules specify. Under the Levenshtein ratio
   the same list has a median of 0.92 and a maximum of 0.97.
2. The prefilter is unsound on its own terms. Its stated justification is that
   pairs outside the length band cannot reach 80% identity under that
   definition, but a short reference fully contained in a longer candidate
   reaches 1.0 — removing the band raises the maximum from 0.800 to 1.000 and
   puts 10 candidates over the cap by the submission's own measure.

This is a documented methodological substitution, not misconduct, and the
authors themselves write that the organisers' screen remains authoritative. It
is reported here because it is checkable and because the same substitution would
be invisible in a submission that documented less.

## What the writeups add

The competition's 56 public writeups were read alongside the repositories.

- 49 of 56 mention the identity screen; **35 state the Levenshtein ratio**, 19 leave the
  metric unspecified or unmentioned, and 2 describe an alignment-based measure.
  The metric is therefore usually right where it is stated at all — the failure
  above is atypical, not representative.
- **37 of 56 describe enforcing diversity in the top-100**, while in the measurable
  subset every top list is more redundant than its own library.
- Only **18 of 56** report running the organisers' `verify_submission.py`, the one
  check that would catch format and screening problems before submission.

The writeups are the authors' own text and are not redistributed here; only
derived features are committed, in `data/writeup_features.json`.

## Method and literature overlay

Each submission was described from its repository text and code, and the named
tools were looked up in OpenAlex. Matching short acronyms is where this nearly
went wrong: a relevance search returned a cosmic-microwave-background paper for
`QMAP`, a mouse memory study for `CAMP` and a plant bZIP protein for `APEX`. A
work is kept only when the tool name appears in the matched title *and* the work
is about peptides, which resolves 17 of 25 tools and leaves the rest explicitly
unresolved.

![Effect sizes for each declared comparison](results/fig4_method_effects.png)

Three comparisons were declared before the join was inspected; none separates
the submissions.

- **A declared diversity step makes no difference.** 16 of 23 submissions implement
  clustering, similarity capping or per-cluster quotas when choosing the
  top-100, and their redundancy is indistinguishable from the rest
  (rank-biserial -0.16, 95% CI [-0.73, +0.43], q = 0.78). The mechanisms
  are present and they do not work.
- Ranking with a published oracle does not explain the charge shift
  (+0.17 [-0.32, +0.63], q = 0.78), and nor does an explicit charge rule
  (-0.08 [-0.57, +0.44], q = 0.78).

One exploratory comparison is suggestive: the 10 submissions ranking with APEX
have a larger median charge shift than the rest (+0.49 [+0.05, +0.86], p = 0.051).

### A structural observation

APEX is the activity model of the de la Fuente-Nunez laboratory, a challenge
co-organiser, and its published use — generate 50,000 candidates, rank with
APEX, synthesise the top ones — is the shape of the challenge's own submission
format. Close to half the submissions analysed here rank with it. That is not
misconduct and not a claim about intent; it is a property of the dataset, since
the entrants' selection step and the organisers' prior work are not independent.

### Power

With 23 submissions these comparisons detect only large effects. A null means
"not separated at this size", not "no difference".

## Submissions analysed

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
| `dumEinstein/amp-challenge-submission` | MIT | `f2d72337` | -0.028 | 22.0 | 2 |
| `Qingquan173/qiushi-amp-challenge` | NOASSERTION | `25e1388d` | -0.116 | 9.4 | 4 |
| `lakshgoel5/amp_challenge` | BSD-3-Clause | `6ffb3fd1` | -0.178 | 0.8 | 0 |
| `Ascaris-Equi/ampres` | MIT | `28c95183` | -0.248 | 6.6 | 3 |
| `Rebell-Leader/AMP-Challenge` | MIT | `c72e34c0` | -0.288 | 6.8 | 5 |
| `matevz-kovacic/amp-challenge-full-tier` | MIT | `4b64aa8b` | -0.332 | 2.8 | 2 |

## The merged dataset

Every layer is joined into one row per entrant repository in
[`results/master_table.csv`](results/master_table.csv) — 43 rows, 77 columns —
with a data dictionary in `results/master_table_dictionary.md`. Coverage differs
by layer and is carried as explicit flags rather than by dropping rows:
method descriptors for all 43, a matched writeup for 23, phase 0 outcomes,
reference measurements and leaderboard placement for 23. A null means the layer
was never collected for that row, not that the value is zero.

Writeups were matched to repositories by the repository URL where the writeup
gives one, and otherwise by team name, model name and distinctive method
details, keeping only high- and medium-confidence matches. The 27 writeups that
match no repository in the corpus are kept separately in
`results/writeups_unmatched.csv`; most describe submissions whose repository is
private, which the minimum entry tier allowed.

Coverage of the two layers overlaps only partly: 23 repositories have a
writeup and 23 have phase 0 outcomes, but only **13** have both. Ten measured
submissions have no writeup at all, so any comparison between what a team wrote
and what its artefacts show rests on those 13 rows, not on 23.

### Where the writeup and the code disagree

For the 23 repositories that have both a writeup and a description derived
from their code — not the same 23 that have phase 0 outcomes — the two agree on the
generator family in 16 cases and on whether the top-100 selection enforces
diversity in 17. The disagreements are in `results/declared_versus_code.csv`.

This is an upper bound on substantive divergence, not a measure of it: both
sides are language-model extractions, so a mismatch can be an extraction error
on either side as easily as a real difference between what a team wrote and what
it ran. It is reported because it bounds how much weight the writeup-derived
columns can carry, and because the cases themselves are worth reading.

## Reproducing

```bash
uv sync
uv run python scripts/run_phase0.py
uv run python scripts/run_overlay.py
uv run python scripts/run_reference_pressure.py
uv run python scripts/run_leaderboard.py
uv run python scripts/make_figures.py
uv run python scripts/build_master.py
```

Discovery, download and analysis take a few minutes on one core. A `GITHUB_TOKEN`
raises the API rate limit but is not required.

## Data and attribution

No third-party sequence data and no writeup text is redistributed.
`data/manifest.json` records the repository, file path and commit SHA of every
analysed file, and the fetcher pulls them from GitHub at that pinned commit.

## Method notes

- **Net charge** is the side-chain sum at pH 7.0 with K and R at +1, H at +0.1,
  D and E at -1; free termini cancel.
- **Hydrophobic moment** is the Eisenberg consensus moment, maximum over sliding
  windows of 11 residues at 100 degrees per residue.
- **Sequence similarity** is the indel-based normalised similarity, which is what
  `Levenshtein.ratio` computes and what the rules call the Levenshtein ratio.
- **Cliff's delta threshold** of 0.33 follows Romano et al. (2006) and was
  declared before the analysis.

## Development

Lint, formatting and type checks are strict. There is no CI; run them locally
before committing:

```bash
uv run ruff check src scripts
uv run ruff format --check src scripts
uv run ty check src scripts --error all
```

Ruff runs with `select = ["ALL"]`; the only rules switched off are the two that
contradict the formatter and the per-file copyright header. `ty` runs with every
rule raised to error, and warnings fail the run.

## Status

Phase 0 is complete. This repository's phase 1 — executing the submissions,
checking byte-level reproducibility against the organisers' validator, and
scoring all libraries on a common footing with seqme — has not started.

The challenge's own phase 1 is over: the Aggregation Score leaderboard is public
and the top 20 have advanced to synthesis. Wet-lab results (MIC across 20 strains
and HC50) are expected in 2027.

This is an independent analysis and is not affiliated with the challenge
organisers.

## License

MIT.

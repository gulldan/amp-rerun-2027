# Data dictionary: results/master_table.csv

One row per entrant repository. 43 rows, 77 columns.

| Columns | Meaning |
|---|---|
| `repo, owner, license, is_fork, parent, created, size` | repository identity |
| `duplicate_of` | set when the same project is committed under another account |
| `commit, library_path, top_path` | the exact artefacts analysed, pinned by commit |
| `has_outcomes, has_writeup, has_method` | coverage flags: which layers exist for this row |
| `method_*` | method descriptors extracted from the repository's own text and code |
| `writeup_*` | features extracted from the matched competition writeup |
| `outcome_*` | phase 0 measurements of the library-to-top-100 step |
| `reference_*` | closeness of the top-100 to the challenge reference set |
| `leaderboard_*` | where the submission sits on the published phase 1 leaderboard |

Coverage:

- method descriptors: 43 of 43
- matched writeup: 23 of 43
- phase 0 outcomes: 23 of 43

A null in a layer means that layer was never collected for that row, not that the value is zero.

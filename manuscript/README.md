# Manuscript package

Readable publication build source for the final manuscript.

## Current status

Written BTLA publication clearance is **not** recorded
(`../release/BTLA_PUBLICATION_CLEARANCE.md`). Therefore this directory contains
only the public build entry point, metadata, bibliography scaffold and LaTeX
template stubs.

Withheld until clearance:

- `manuscript.md`
- `figures/figure_1_model_architectures.png`
- `figures/figure_2_benchmark_framework.png`
- `tables/table_1_top25_rankings.png`
- `tables/table_2a_gremln_evidence.png`
- `tables/table_2b_genie3_evidence.png`
- `tables/table_3_evidence_summary.png`
- `output/BTLA_GREmLN_GENIE3_manuscript.pdf`

## Build

```bash
python manuscript/build_manuscript.py
```

Without clearance the command exits successfully with
`WITHHELD_PENDING_BTLA_CLEARANCE` and writes `output/build_status.json`.
Paths are repository-relative only.

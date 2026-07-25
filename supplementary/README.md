# Supplementary package

Readable supplementary build source.

## Current status

Written BTLA publication clearance is **not** recorded
(`../release/BTLA_PUBLICATION_CLEARANCE.md`). This directory contains only the
public build entry point and empty staging folders.

Withheld until clearance:

- `BTLA_GREmLN_GENIE3_Supplementary_Information.pdf`
- `BTLA_GREmLN_GENIE3_Supplementary_Information.docx`
- figures, tables, captions and machine-readable derived tables

## Build

```bash
python supplementary/build_supplementary_materials.py
```

Without clearance the command exits successfully with
`WITHHELD_PENDING_BTLA_CLEARANCE` and writes `manifests/build_status.json`.
Paths are repository-relative only.

Authorised users with local restricted inputs may continue to use the existing
scripts under `scripts/build_supplementary_materials.py` and
`scripts/supplementary/` privately; those outputs remain gitignored.

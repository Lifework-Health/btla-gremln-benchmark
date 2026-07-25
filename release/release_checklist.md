# Release checklist — manuscript-v1 (public-code-only)

Branch: `release/manuscript-v1`  
Base: latest `origin/main` at prep time  
Policy: written BTLA clearance **NOT OBTAINED** → code-and-public-data-only

## Branch safety

- [x] Clean worktree created from latest `origin/main`
- [x] Dirty analysis worktree left untouched and inventoried
- [x] GREmLN submodule initialised at `e1c5d8edbe2fe96568ff5451f15bc691722bb6a1`
- [x] No push to `main`

## Publication gate

- [x] `release/BTLA_PUBLICATION_CLEARANCE.md` records unresolved clearance
- [x] Manuscript PDF / source withheld
- [x] Supplementary PDF / DOCX withheld
- [x] BTLA-derived figures/tables/rankings/multiomics/Paperclip joins removed from release branch
- [x] Superseded report not republished; archive tombstone added

## Documentation

- [x] README rewritten to final scientific framing without gated findings
- [x] CITATION.cff TODOs replaced; no invented DOI
- [x] data/README.md, LICENSE, THIRD_PARTY_NOTICES.md updated
- [x] Obsolete active report retired

## Builds

- [x] `python manuscript/build_manuscript.py` → `WITHHELD_PENDING_BTLA_CLEARANCE`
- [x] `python supplementary/build_supplementary_materials.py` → `WITHHELD_PENDING_BTLA_CLEARANCE`
- [x] Repository-relative paths only in public build entry points

## Audits

- [x] Stale-language audit (`release/stale_language_audit.md`)
- [x] Path/secret audit (`release/path_secret_audit.md`)
- [x] Prohibited formats / large-file check
- [x] CFF validation
- [x] Fresh-clone verification

## GitHub

- [ ] Push `release/manuscript-v1`
- [ ] Open PR (do not merge)
- [ ] Record Actions status in completion report

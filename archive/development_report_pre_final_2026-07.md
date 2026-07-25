# Superseded development report

> **Superseded development report.** This document contains earlier
> model-construction, validation and result framing that was replaced by the
> final manuscript. It must not be cited as the canonical benchmark report.

## Status

The former active path `report/btla_gremln_benchmark.md` has been retired.

Because written BTLA publication clearance has **not** been recorded
(`release/BTLA_PUBLICATION_CLEARANCE.md`), the full superseded report text is
**not republished** in this public release branch. Republishing it would
redistribute BTLA-derived candidate identities, effect-size language and older
validation framing without clearance.

## What replaced it

| Former framing | Final framing (public documentation only) |
|---|---|
| CRISPRi as orthogonal / independent validation | CRISPRi as internal perturbational corroboration |
| Model construction from non-targeting control cells | 50,000 Stim8hr **targeting** cells (12,500 per donor) |
| Two independent methods | Graph-prior value-add: GREmLN receives mapped GENIE3 prior |
| Spearman / mean confirmed-target fraction as principal results | Evidence streams assessed after rankings are fixed; no composite score |
| Formal superiority decision rule on those old metrics | No clear and consistent superiority claimed in public docs without clearance |
| Literature evidence as provisional | Audited, human-reviewed Paperclip tiers (when cleared for release) |

## Canonical manuscript source

When written clearance is recorded, the canonical manuscript source will live at:

`manuscript/manuscript.md`

Until then, `python manuscript/build_manuscript.py` exits with
`WITHHELD_PENDING_BTLA_CLEARANCE`.

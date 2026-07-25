# btla-gremln-benchmark

Public code and reproducibility scaffolding for comparing **GREmLN** against the
**GENIE3** regulatory graph supplied as its prior for BTLA-response transcription-factor
prioritisation in human CD4⁺ T cells.

> **Publication gate:** written BTLA publication / redistribution clearance has
> **not** been recorded. This release is **code-and-public-data-only**.
> See [`release/BTLA_PUBLICATION_CLEARANCE.md`](release/BTLA_PUBLICATION_CLEARANCE.md).

## Scientific question

Does GREmLN add biological prioritisation value beyond the GENIE3 regulatory graph
supplied as its prior?

## Models compared

| Model | Role |
|---|---|
| **GENIE3** | Tree-based co-expression graph inference on ComBat-adjusted expression |
| **GREmLN** | Graph-aware transcriptomic foundation model run on matching pre-ComBat expression with the **mapped GENIE3 graph as prior** |

This is a **graph-prior value-add** comparison, not a comparison of two independent
methods on identical numerical inputs, and not a claim that the models are equivalent.

## Data resources

- **Public CD4 Perturb-seq:** [CZI genome-scale T-cell Perturb-seq](https://virtualcellmodels.cziscience.com/dataset/genome-scale-tcell-perturb-seq)
- **GREmLN model / repository:** [GREmLN model page](https://virtualcellmodels.cziscience.com/model/gremln) · [czi-ai/GREmLN](https://github.com/czi-ai/GREmLN)
- **BTLA study data:** access-restricted; not redistributed here ([`data/README.md`](data/README.md))

## Benchmark design (canonical construction)

Public, clearance-independent construction facts:

- 50,000 quality-controlled **targeting** CD4 T cells
- 8 h stimulated condition (Stim8hr)
- 12,500 cells per donor × four donors
- 4,000 highly variable genes
- GENIE3 used ComBat-adjusted expression
- GREmLN used the corresponding pre-ComBat expression
- GREmLN received the mapped GENIE3 graph as its prior
- Non-targeting controls were **excluded** from model construction

Benchmark design after rankings are fixed uses internal CRISPRi corroboration,
audited human-reviewed literature evidence, and BTLA study molecular associations
when authorised users regenerate them locally. Missing coverage is not negative
evidence. No composite score is constructed. No formal equivalence test is performed.

BTLA-derived counts, candidate identities, effect sizes and conclusions are
**withheld** from this public README until written clearance is recorded.

## Main findings

Public documentation does **not** republish BTLA-derived numerical findings while
clearance is unresolved. Authorised analyses follow the framing that:

- CRISPRi is **internal perturbational corroboration** (not orthogonal or independent validation)
- Paperclip literature evidence is audited and human-reviewed (not “provisional”)
- Activation-associated mRNA is contextual
- Protein and phosphosite results are **separate** molecular associations
- Superiority requires consistent advantage across evidence streams; none is asserted here without clearance

## Repository structure

```
btla-gremln-benchmark/
├── README.md
├── LICENSE                         # MIT for repository code only
├── THIRD_PARTY_NOTICES.md
├── CITATION.cff
├── environment.yml
├── requirements-lock.txt
├── config/benchmark_config.yaml
├── data/                           # manifests + access rules (no raw BTLA data)
├── resources/                      # public TF list
├── notebooks/                      # 01–04 construction / benchmark / figures
├── scripts/                        # build and audit helpers
├── manuscript/                     # gated manuscript build entry point
├── supplementary/                  # gated supplementary build entry point
├── archive/                        # superseded development-report notice
├── release/                        # clearance, checklist, manifests, audits
└── third_party/GREmLN/             # pinned submodule
```

## Reproduction instructions

```bash
git clone --recurse-submodules git@github.com:Lifework-Health/btla-gremln-benchmark.git
cd btla-gremln-benchmark
conda env create -f environment.yml
conda activate btla-gremln-benchmark
# GPU PyTorch for notebook 02 (match your CUDA), e.g.:
pip install torch==2.4.1 --index-url https://download.pytorch.org/whl/cu121
```

Public stages:

1. Obtain CD4 Perturb-seq and the GREmLN checkpoint ([`data/README.md`](data/README.md)).
2. Run notebooks `01` → `02` for public model construction.
3. Notebooks `03`–`04` and supplementary/manuscript builds require authorised BTLA inputs.

Gated builds (expected without clearance):

```bash
python manuscript/build_manuscript.py
# -> exits 0 with WITHHELD_PENDING_BTLA_CLEARANCE

python supplementary/build_supplementary_materials.py
# -> exits 0 with WITHHELD_PENDING_BTLA_CLEARANCE
```

Restricted stages stop with a clear access message; they do not imply a broken repository.

## Public versus restricted outputs

| Public | Restricted / withheld |
|---|---|
| Code, configs, manifests, model-registry provenance | BTLA source transcriptomics / proteomics / phosphoproteomics |
| GENIE3 / GREmLN construction workflow | BTLA-derived figures, tables, rankings |
| CD4 Perturb-seq download instructions | Manuscript PDF; supplementary PDF/DOCX |
| GREmLN submodule + checkpoint download instructions | Effect sizes; phosphosite IDs; candidate-level joins |
| Release clearance / audit documents | Anything prohibited by `data/README.md` |

## Manuscript and supplementary files

Canonical paths (populated only after clearance):

- `manuscript/manuscript.md`
- `manuscript/output/BTLA_GREmLN_GENIE3_manuscript.pdf`
- `supplementary/BTLA_GREmLN_GENIE3_Supplementary_Information.pdf`
- `supplementary/BTLA_GREmLN_GENIE3_Supplementary_Information.docx`

Presently withheld: see `release/BTLA_PUBLICATION_CLEARANCE.md`.

## Citation

See [`CITATION.cff`](CITATION.cff). Please also cite GREmLN, GENIE3, CSLS and the
CZI Perturb-seq resource as appropriate.

## Licence

Repository code: MIT (`LICENSE`). GREmLN, datasets and uncleared BTLA materials
retain separate terms (`THIRD_PARTY_NOTICES.md`).

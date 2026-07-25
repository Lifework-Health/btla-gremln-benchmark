# Third-party notices

## Repository code

Unless otherwise noted, source code in this repository is licensed under the MIT
License (`LICENSE`).

## GREmLN submodule

`third_party/GREmLN` is a git submodule of
[czi-ai/GREmLN](https://github.com/czi-ai/GREmLN). It retains its own upstream
licence and terms. Checkpoint weights are **not** committed here; download them
from the upstream model page under those terms.

Pinned commit: see `.gitmodules` and `git submodule status`.

## Datasets

| Resource | Terms |
|---|---|
| CZI genome-scale T-cell Perturb-seq (CD4) | Public dataset terms (CZI / MIT for the referenced release). Not redistributed as raw matrices in this repository. |
| BTLA transcriptomics, proteomics, phosphoproteomics | **Access-restricted.** Not covered by the repository MIT licence. Not redistributed here. |
| Human TF list (pySCENIC / Lambert) | Upstream resource terms; small list committed under `resources/`. |

## Manuscript and figures

Manuscript text, figures and tables that disclose BTLA-derived findings are
**not** covered by the code MIT licence for redistribution until written
publication clearance is recorded in `release/BTLA_PUBLICATION_CLEARANCE.md`.
They are withheld from this release branch.

## Restricted data

Restricted BTLA source data and uncleared derived artifacts are **not** licensed
for redistribution by this repository. Possession of the code does not confer
rights to those data.

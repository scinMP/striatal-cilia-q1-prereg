# Striatal cell classes and the primary-cilium gene program (Q1): pre-registered analysis

**Status:** analysis pipeline and plan frozen on 2027-01-01 (commit `0dc059b`, tag `prereg-v1`), before any expression data were analysed. No results exist at the time of this commit. Any change to the code or configuration after the freeze is recorded as a dated, justified deviation.

## Question

In human post-mortem striatum, does the expression of the primary-cilium gene program differ between cell classes within the same donors?

| Contrast | Classes | Predicted direction |
| --- | --- | --- |
| Primary | cholinergic interneurons (CHOL) minus projection neurons (PROJ = D1 + D2 spiny projection neurons) | negative |
| Secondary | PV interneurons (PV) minus PROJ | none pre-specified |
| Secondary | PV minus CHOL | none pre-specified |

The primary prediction comes from imaging work in mouse and human striatum reporting that cholinergic interneuron cilia are affected differently from those of the predominant spiny projection neurons (Khan et al., PNAS 2024;121(32):e2402206121). That work leaves open why the cell classes differ in sensitivity. This analysis asks only whether the cilia *gene-expression program* differs by cell class in a large donor-level human snRNA-seq atlas. It is a calibration study of a pre-specified pipeline. It is not a test of any disease mechanism.

Whichever way the result falls, it is informative: a difference in the predicted direction, a difference in the opposite direction, no difference, or a result too imprecise to say anything.

## Data (not included in this repository)

Burger et al., *Cell* 2026, 189(23):7369–7385.e18 (DOI 10.1016/j.cell.2026.10.026); data at Zenodo record 24403272 (DOI 10.5281/zenodo.24403272), licence CC BY 4.0 with the BICAN-BY-NR condition (no attempts to re-identify donors).

- 178 donors; this analysis uses the caudate (CaH) and putamen (Pu) `.h5ad` files (26 files). All were MD5-verified against Zenodo, and checked for duplicate nuclei by content.
- Expression matrix X is unnormalised CellBender counts. Classes come from the atlas's own `annotation_sub_class` labels (`cholinergic_GABA`, `FS_PTHLH-PVALB_GABA`, `STR_D1_SPN`, `STR_D2_SPN`).
- Donor identifiers are never printed or published. The local donor map is excluded from the repository.

## Design

- **Unit of analysis:** the donor. Within each donor and library (one `.h5ad` file), classes are compared as pseudobulks, so batch effects cancel within the pair. Donor-level estimates are then averaged (equal donor weights are primary) and tested across donors.
- **Equal nuclei per pair:** the larger class is randomly downsampled (fixed seed) to the size of the smaller, so the contrast is not driven by nuclei counts. Minimum 10 nuclei per class per pair (primary).
- **Score:** mean log-CPM of the gene set (TMM-normalised; library size excludes all gene-set genes) minus the mean over 500 random gene sets matched on expression (matched on the pooled mean expression of the two classes in the contrast).
- **Gene set (primary):** `genes/cilia_primary.txt`, the intersection of SCGSv2 (Vasquez et al. 2021, Mol Biol Cell 32:br13) and CiliaCarta (van Dam et al. 2019, PLoS ONE 14:e0216705), harmonised to HGNC approved symbols. The header of the file records the source hashes. Genes absent from the data are dropped and their number reported.
- **Inference:** 95% confidence interval across donors (t-based; bootstrap if nuclei-weighted), with a bootstrap interval and a sign-flip permutation test as checks, plus a set-level empirical p-value against the random sets.
- **Outcome definitions:** *supported* or *opposite* (95% CI excludes 0 with or against the predicted sign); *differs* (no predicted sign); *equivalent* (90% CI inside ±0.10 log2); otherwise *inconclusive*. The ±0.10 log2 margin is a stated judgment, not a data-derived value.
- **Primary cohort:** `metadata_core`, donors with no metadata exclusion (147 of 178 in the atlas paper).
- **Validity checks:** class marker gene sets must behave as expected (positive controls) or the region is not interpreted. Motile-cilia genes serve as a negative control.

### Pre-declared sensitivity analyses

QC-clean cohort; all donors; at least 20 nuclei per class; nuclei-weighted donor means; PMI ≤ 24 h; adjusted estimate (age, sex, PMI, RQS, contamination, biobank); leave-one-village-out; caudate-versus-putamen agreement; and a village-pooled run (`q1_config_village.json`, pools libraries for a donor; mixes assay chemistries).

## Known limits

- The cholinergic class is small: in caudate, 67 primary-cohort donors reach 10 nuclei per class, and 12 reach 20. The 20-nucleus sensitivity analysis is underpowered and will be reported as such.
- Gene expression is not ciliation. This analysis cannot show that cilia themselves are more or less present in any cell class.
- Post-mortem tissue, and donors are mostly from one sampling village, so the design relies on within-donor contrasts.
- Marker and motile-cilia gene lists were drafted by the authors from the literature and fixed at the freeze.
- The pipeline was validated on synthetic data with a planted effect and on null data (no bias; a false-positive rate of 8.3% over 72 null tests, not distinguishable from 5%). It had not been run on the real files at the time of the freeze.

## Reproducing

```
python q1_analysis.py --config q1_config.json --h5ad <the 26 caudate/putamen .h5ad files> --out results --hash-inputs
python q1_analysis.py --config q1_config_village.json --h5ad <same files> --out results_village --hash-inputs
```

Requires Python with `h5py`, `numpy`, `pandas`, `scipy`. `--eligibility-only` prints the donor and nuclei counts per contrast without reading expression. `build_cilia_set.bat` / `make_cilia_set.py` rebuild the gene set from the two supplements, which are not redistributed here. Full details are in `README_q1.md`.

## Use of AI assistance

The pipeline, gene-set builder and analysis plan were developed with substantial help from a large language model (Claude) and reviewed and run by the authors. The decision log of the process is kept as the record of how the design was reached.

## Contact and licence

Contact: Om Chhaya, omchhaya9@gmail.com. Questions and corrections can also be raised as issues on this repository (GitHub account scinMP).

Licence: the code, configuration files and documentation in this repository are released under the MIT Licence (see LICENSE). The licence does not cover the data. The Burger et al. atlas is used under its own terms (CC BY 4.0 with the BICAN-BY-NR condition), and the SCGSv2 and CiliaCarta supplements belong to their publishers, which is why neither is redistributed here.

Suggested citation: Chhaya O, et al. Striatal cell classes and the primary-cilium gene program (Q1): pre-registered analysis plan and pipeline. GitHub, scinMP/striatal-cilia-q1-prereg, tag prereg-v1, commit 0dc059b, 2027-01-01.

# Q1 pipeline (Plan C): primary-cilium program across striatal cell classes

Question: does the primary-cilium gene program differ between cholinergic interneurons, PV interneurons
and projection neurons (D1 + D2 SPN) within the same donors, in the order that imaging shows?
Status: DRAFT. Tested only on synthetic data. Not yet run on Burger et al. data.

## Files
- `q1_analysis.py`   the pipeline (needs Python 3.10+, numpy, pandas, scipy, h5py; no anndata needed)
- `q1_config.json`   every choice that can change a result (classes, contrasts, thresholds, specs, margin)
- `genes/`           gene-set files. `cilia_primary.txt` is NOT included: build it first (below)

## Step 0 - build the primary gene set (before opening any expression)
`genes/cilia_primary.txt` = SCGSv2 intersect CiliaCarta, harmonised to HGNC approved symbols.
1. Download the gene tables from the supplements of Vasquez et al. 2021 (MBoC, SCGSv2) and van Dam et al. 2019
   (PLoS One, CiliaCarta) into this folder.
2. Run `build_cilia_set.bat` from PowerShell inside `q1` (`.\build_cilia_set.bat`). Nothing to edit: it finds python, downloads the supplements if it can, picks the gene column itself and prints a report.
3. The same run downloads the HGNC complete set, maps every
   gene (approved symbol, Ensembl ID, unique previous symbol, unique alias; ambiguous or unmapped tokens
   are listed, never guessed), intersects on HGNC ID, and writes the set with source hashes in its header.
The marker and motile-cilia files are drafts written from recall; review them before freezing.

## Step 1 - eligibility (reads obs only, no expression; about a minute)
    python q1_analysis.py --config q1_config.json --h5ad *.h5ad --out elig --eligibility-only
Prints observed regions and labels, donors per contrast under each cohort and threshold, villages per
donor, var columns and first gene names, and how many genes of each set exist in var.
If var_names are Ensembl IDs, set `columns.gene` in the config to the symbol column.

## Step 2 - freeze
Decide the open values in the config (equivalence_margin, short_pmi threshold, gene lists). Commit the
config, gene files and script to a dated repository and record the commit hash and a timestamp
(OSF or GitHub release). Only then run step 3.

## Step 3 - run
    python q1_analysis.py --config q1_config.json --h5ad *.h5ad --out results --hash-inputs
Writes results.json, results_table.csv, donor_level_differences.csv (anonymous labels) and plan_pairs.csv.
`donor_map_LOCAL_ONLY.csv` links labels to donor IDs: do not publish it.

## Unit of pairing
Each h5ad file is one library (village x assay x region, sometimes a suffix such as _redo, _29k, _40k). Class contrasts are taken within a donor x library sample. Run the content-based duplicate check first: a `_redo` file may re-contain nuclei from its original, and the same donor would then be counted twice.

Sensitivity run that pools a village's libraries (GEX, GEMX, _redo, _29k/_40k) within a donor: copy
`q1_config.json`, set `"pair_unit": "village"`, and run into a different `--out` folder. It recovers donors whose
cholinergic nuclei are split across libraries, but it mixes chemistries, so it is a sensitivity run and not primary.

## What the outcomes mean
supported / opposite: 95% CI excludes 0 in / against the predicted direction (CHOL minus PROJ predicted
negative). differs: excludes 0, no direction predicted. equivalent: 90% CI inside +/- margin (no difference
larger than the margin). inconclusive: none of these. Results are informative under every outcome, but
only if `validity.pipeline_validated` is true (class markers move the expected way).

## Tested on synthetic data
- Planted CHOL drop of 0.58 log2: recovered as -0.52 to -0.54 (about 90%), outcome "supported" in both regions.
- 12 null replicates: mean estimate -0.001 (no bias); 95% CI excluded 0 in 8.3% of primary tests (6/72).
  Not distinguishable from 5%, but not proven conservative either.
- Positive controls passed 144/144 expected contrasts; motile-cilia negative control equivalent in 70/72.
- Class-specific expression matching (an earlier design) cancelled the planted effect; now matched on the
  pooled expression of the two classes with shared random sets.
- Output is deterministic for a fixed seed.

## Not implemented yet
Fixed-count downsampling is built in (equal nuclei per pair), but these are not: reference-mapping label
agreement filter, independent re-implementation, containerisation, CI on synthetic data.

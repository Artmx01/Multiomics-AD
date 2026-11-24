# Multiomics-AD

## Description:
This repository describes the workflow to construct multilayer networks from AD ROSMAP subjects. 

## Analysis workflow:

### 1. Data
1.1 Get Data

1.2 Filter metadata: Subjects with 3 omics & AD/Control (DMS-5)

### 2. Preprocessing
2.1 methyl450k_QA.R

2.2 methyl450k_QC.R

2.3 methyl450k_QA_post_QC.R

2.4 RNAseq_QA.R

2.5 RNAseq_QC.R

2.6 RNAseq_QA_post_QC.R

2.7 mirRNA_nanostring_QA.R

### 3. SGCCA

The scripts of steps 1–3 are in `workflow/scripts/` and are run by hand.

### 4. Networks (Snakemake)
Multilayer networks (CpGs + genes + miRNAs) with ARACNe-AP, one per condition (AD, control), from the SGCCA stable features.

1. Copy the 6 tables written by `3.4_fit_SGCCA_&_stability.R` (`<layer>_<condition>_data_networks.tsv`) into `resources/sgcca/`.
2. Run the workflow:

```bash
mamba env create -f workflow/envs/multiomics-ad-smk.yaml
conda activate multiomics-ad-smk
snakemake --workflow-profile workflow/profiles/default --cores 8 --resources mem_gb=14
```

Steps (all in `workflow/Snakefile`):
- `combine_layers`: stacks the 3 layers of a condition into one matrix (same samples).
- `aracne_regulators`: every feature is a regulator.
- `install_aracne`, `aracne_threshold`, `aracne_bootstrap` (150), `aracne_consolidate`: ARACNe-AP.
- `filter_edges`: one row per pair of features, layer of both ends and edge type; removes CpG–CpG edges (as in Ochoa et al. 2021, 2023, *Front Genet*).

Outputs: `results/03_multilayer_network/multiomicsNet_{AD,control}.tsv` and `edgeTypes_{AD,control}.tsv` (edges per type).


# Integrating GEMs with scRNA-seq data

> Upstream repository: [qwerty239qwe/scRNA-pipeline](https://github.com/qwerty239qwe/scRNA-pipeline)

This repo contains the Python and R scripts specific for scRNA-seq data from Tsai's lab.
Please note that the code in this repo cannot be generalized to other scRNA-seq or bulk RNA-seq data .

## Installation

pipeGEM must be installed before running the analysis below.
```bash
pip install pipegem

```

Installing the Gurobi solver is strongly recommended! (A solver used for solving LP problems)
Please refer to:
https://www.gurobi.com/academia/academic-program-and-licenses/

It's free for academic named-users:
https://www.gurobi.com/features/academic-named-user-license/

For R, Seurat and DropletUtils are needed to convert the data into CPM unit gene expression data.


## Usage

### Step 1. Convert the raw counts to CPM
This step convert the input seurat objects to a h5ad file and aggregate the data to CPM unit gene data (with suffix _th_cpm.csv and _cpm.csv)

Note: prefix (-p) used here will be the prefix of the model and will be used to create a config file named gene_data_{prefix}.toml

```bash
Rscript ./R/to_mtx.R CD4_Regresscc_obj
Rscript ./R/to_mtx.R CD8_Regresscc_obj

python ./scripts/to_cpm.py -f CD4_Regresscc_obj -p CD4
python ./scripts/to_cpm.py -f CD8_Regresscc_obj -p CD8
```

### Step 2. Download and process the template model
This should generate ./results/rescaling_hams_fa/, ./results/functionality_test_hams_fa/, and ./results/consistency_test_hams_fa/

```bash
python ./scripts/process_templ_model.py

```

These precomputed results are also available as tarballs on the [Releases](https://github.com/ntumitolab/scRNA-pipeline/releases) page. If you download them, extract all three into `results/` and skip this step:

```bash
tar -xJf rescaling_hams_fa.tar.xz -C results/
tar -xJf consistency_test_hams_fa.tar.xz -C results/
tar -xJf functionality_test_hams_fa.tar.xz -C results/
```

### Step 3. Find gene expression thresholds
This step creates threshold analysis result files for the cpm_th data (in ./results/threshold)
```bash
python ./scripts/find_threshold.py -p CD4
python ./scripts/find_threshold.py -p CD8

```


### Step 4. Data integration
This step integrate the template model with RNA-seq data, and uses the OCR data to adjust the constraints of the models.


```bash
python ./scripts/integrate_rna.py -p CD4
python ./scripts/integrate_rna.py -p CD8

# This adjusts OCR-related reactions' constraints. Input file (-i) should be a seahorse table with Sample, Group, and Measurement columns.
python ./scripts/integrate_ocr.py -i ./data/Seahorse_TsaiLab.xlsx
```


### Step 5. Flux simulation
Perform RIPTiDe algorithm to sample metabolic fluxes
Output folder (saved_path) and other settings can be changed in the ./configs/RIPTiDe.toml

```bash

# this will take a while..
python ./scripts/flux_sampling.py -p CD4
python ./scripts/flux_sampling.py -p CD8
```

Precomputed RIPTiDe flux-sampling outputs for all 248 samples are also available on the [Releases](https://github.com/ntumitolab/scRNA-pipeline/releases) page (`precomputed-results-v1`), grouped by T-cell subtype and treatment (e.g. `fluxes_CD4_Active_Mock.tar.xz`). Each archive already contains decompressed `flux_df.csv` files. Download the groups you need, extract them into `results/fluxes/`, and skip this step:

```bash
tar -xJf fluxes_CD4_Active_Mock.tar.xz -C results/fluxes/
```

Verify downloads with `fluxes_sha256sums.txt` from the same release. To rebuild the archives from a local `results/fluxes/` tree, run `python ./scripts/package_fluxes.py` (add `--upload` to refresh the release).

### Step 6. Pathway analysis and visualization(optional)
Perform pathway analysis and draw the results (optional).
Output folders can be changed in the ./configs/flux_investigation.toml


```bash

# If -v (or --visualize) is not assigned, the program won't generate any plot
python ./scripts/pathway_analysis.py -p CD4
python ./scripts/pathway_analysis.py -p CD8

# This generates the plots for flux distribution and pathway analysis stat
python ./scripts/pathway_analysis.py -p CD4 -v
python ./scripts/pathway_analysis.py -p CD8 -v

```

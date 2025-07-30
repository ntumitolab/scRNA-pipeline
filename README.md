# Integrating GEMs with scRNA-seq data
This repo contains the Python and R scripts for analyzing scRNA-seq data from Tsai's lab.


## Installation

pipeGEM must be installed before running the analysis below.
```bash
pip install pipegem

```

Installing Gurobi solver is strongly recommanded! (A solver used for solving LP problems)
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

python ./scripts/integrate_ocr.py -i ./data/Seahorse_TsaiLab.xlsx
```


### Step 5. Flux simulation
Perform RIPTiDe algorithm to sample metabolic fluxes

```bash

# this will take a while..
python ./scripts/flux_sampling.py -p CD4
python ./scripts/flux_sampling.py -p CD8
```



### Step 6. Pathway analysis




### Step 7. Visualization

python ./script... --reactions MAR04097 
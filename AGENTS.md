# AGENTS.md

Lab-specific scRNA-seq + Human-GEM integration pipeline (Tsai lab). Not generalizable to other data. Most modeling logic lives in the external `pipeGEM` package: steps 3–5 and 7 are thin wrappers passing `configs/*.toml` into `pipeGEM.cli._utils`, while steps 2, 6, and 8 add local preprocessing, constraint-adjustment, and plotting logic.

## Setup

- No `pyproject.toml`, `requirements.txt`, lockfile, CI, tests, or linter. Do not invent `pytest`/`ruff` commands.
- Install: `pip install pipegem` (PyPI name is lowercase `pipegem`, **import name is `pipeGEM`** — verify with `python -c "import pipeGEM"`). `pipeGEM` is not guaranteed to be installed in the current environment (`python3` here lacks it, and `python` may not be on `PATH`). Other Python deps inferred from imports: `pandas`, `scanpy`, `cobra`, `numpy`, `matplotlib`, `seaborn`, `tqdm`, `pint`, `requests`, `openpyxl` (for `read_excel`).
- R step needs `Seurat` + `DropletUtils`; `R/to_mtx.R` auto-installs missing packages (`DropletUtils` via `BiocManager`).
- Gurobi is strongly recommended: `configs/model.toml` sets `solver = "gurobi"` for functionality testing, and precomputed RIPTiDe results also used Gurobi.
- Inputs not in the repo: `.rds` Seurat objects (gitignored via `*.rds`) and `data/Seahorse_TsaiLab.xlsx` (**not** gitignored — do not commit it). `model/Human-GEM.yml` **is** tracked in git.

## Pipeline (strict order — each step consumes the previous step's outputs)

Run all commands from the repo root; scripts use relative `./data`, `./results`, `./model` paths.

1. `Rscript ./R/to_mtx.R <obj_name>` — writes 10x sparse counts (`./data/<obj_name>/`, from `seuratObj@assays$RNA$counts`) and `./data/<obj_name>_meta.csv`. Positional args: `[file_name] [folder]` (defaults `CD4_Regresscc_obj`, `./data`).
2. `python ./scripts/to_cpm.py -f <obj_name> -p <PREFIX>` — writes `<obj_name>.h5` (h5ad format), `<obj_name>_th_cpm.csv`, and `<obj_name>_cpm.csv`, and **generates** `configs/gene_data_<PREFIX>.toml` + `configs/gene_data_<PREFIX>_th.toml` from `configs/gene_data_tmpl.toml`. Those generated configs (with absolute `input_file_path`s) are what later steps read; they are untracked and **not** gitignored. Re-run `to_cpm.py` after moving data.
3. `python ./scripts/process_templ_model.py` — downloads `model/Human-GEM.yml` if missing (see gotcha below — its existence check currently fails on Linux), then preprocesses it into `results/{rescaling,consistency,functionality}_test_hams_fa/`. Skip by extracting the `dist/*.tar.xz` precomputed tarballs into `results/` instead (already extracted locally).
4. `python ./scripts/find_threshold.py -p <PREFIX>` — reads **both** `gene_data_<PREFIX>_th.toml` and `gene_data_<PREFIX>.toml` from step 2; writes `results/threshold/rFASTCORMICS/`.
5. `python ./scripts/integrate_rna.py -p <PREFIX>` — needs steps 3–4; writes `results/gene_data_integration/rFASTCORMICS/`.
6. `python ./scripts/integrate_ocr.py -i ./data/Seahorse_TsaiLab.xlsx` — needs step 5 and `results/rescaling_hams_fa/`; writes `results/gene_data_integration/ocr_constrained/*.json`. (`-i` defaults to `./data/Seahorse_TsaiLab.xlsx`.) **Must run before flux sampling**: `configs/multi_model.toml` points `models_input_path` at `ocr_constrained/{}.json`.
7. `python ./scripts/flux_sampling.py -p <PREFIX>` — RIPTiDe sampling, `sampling_n = 1000` in `configs/RIPTiDe.toml`; slow ("this will take a while"). Output: `results/fluxes/<sample>/` (`saved_path = "./results/fluxes/{}"`).
8. `python ./scripts/pathway_analysis.py -p <PREFIX> [-v]` — reads `configs/flux_investigation.toml`, `configs/RIPTiDe.toml`, `configs/gene_data_<PREFIX>.toml`, and `data/r_sys.json`. Without `-v`/`--visualize` it writes tables only (`results/pathway_analysis/tables/`), no plots (`results/pathway_analysis/figs/`).

`<PREFIX>` is `CD4` / `CD8` in practice and is baked into every generated filename and sample column name.

## Conventions and gotchas

- **`Path(__file__) / "../../..."` (missing `.parent`) in every script except `integrate_ocr.py`.** Verified locally on Linux: `exists()`/`is_file()` silently return `False` and `open()` raises `NotADirectoryError` unless `.resolve()` (or `.parent`) is used. This affects configs, `data/gene_symbol`, `data/r_sys.json`, and `model/Human-GEM.yml` — notably, `process_templ_model.py`'s `.is_file()` check misses the tracked `model/Human-GEM.yml` and tries to re-download it. Check this before blaming `pipeGEM`.
- **`scripts/integrate_ocr.py`:** calls `saved_model_path.mkdir(parent=True, ...)` (`parent` is not a `mkdir` kwarg; raises `TypeError` — should be `parents=True`). Hardcodes groups `OTX`/`Mock` (raises `ValueError` for any other label), OCR measurements `Basal`/`ATP_production`, reactions `MAR04898`/`MAR06916`, cell mass conversion (`3e5 * 200 * pg`), and `std_n=3`, and expects Excel columns `Sample`, `Group`, `Measurement`, `Value`.
- **`scripts/to_cpm.py`:** requires metadata columns exactly `type`, `number`, `subtypes`, `Phase` (`_th` aggregates on `type`+`number`; main CPM aggregates on `subtypes`+`type`+`number`+`Phase`). Gene symbols are mapped via `data/gene_symbol` (HGNC TSV: Approved/Previous/Alias symbols → Ensembl ID). `to_adata()` reads module-level `args.folder_path` instead of its `folder_path` parameter.
- **`scripts/find_threshold.py`:** `all([t in s for t in th_name])` iterates over individual **characters** of `th_name` (not `_`-split tokens), so sample matching is character-containment and can mis-match similar names. Also **skips destinations that already exist** — delete stale per-sample folders to re-run.
- **`scripts/pathway_analysis.py`:** parses each flux-result folder stem by splitting on `_` into exactly 5 fields: `t_cell, subtype, treatment, patient, phase`. Expects `result/sampling_result/result/flux_df.csv`, whereas precomputed folders currently in `results/fluxes/` (248 samples: 143 CD4, 105 CD8) store xz-compressed `flux_df.csv.xz` — decompress before running step 8 on them. Also hardcodes the `OXPHOS` reaction list/labels (`MAR06921`, `MAR06911`, `MAR06918`, `MAR06914`, `MAR06916`).
- `configs/*.toml` are the source of truth for paths, thresholds, and output locations (e.g. `RIPTiDe.toml`, `flux_investigation.toml`, `rFASTCORMICS.toml` precompute paths). Edit configs, not script constants, when changing behavior — except where hardcoded as noted above.
- `.gitignore` excludes `results/`, `dist/`, `gene_data_integration/`, `threshold/`, `tmp/`, `__pycache__/`, `.ipynb_checkpoints`, `data/*.csv`, `*.rds`, and `*.h5`. It does **not** exclude `*.xlsx` or generated `configs/gene_data_<PREFIX>*.toml`. Never commit generated results or raw data; the `dist/*.tar.xz` tarballs are local/untracked (canonical copies are on the GitHub Releases page).

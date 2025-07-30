from pipeGEM.cli._utils import read_configs, do_flux_analysis, run_integration_pipeline, find_threshold, load_gene_data
from pipeGEM.utils import parse_toml_file
import pandas as pd
from pathlib import Path
import shutil
import os
import argparse



if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(description='Find the rFASTCORMIC thresholds via cpm_th file and duplicates it for every samples')
    
    parser.add_argument('-p', '--prefix', 
                        help='Prefix for the input data. e.g., CD4')
    
    args = parser.parse_args()
    prefix = args.prefix
    
    config_path = Path(__file__)/ "../../configs/"
    
    configs = read_configs({
        "gene_data_conf": config_path / f"gene_data_{prefix}.toml",
        "model_conf": config_path / "multi_model.toml",
        "threshold_conf": config_path / "threshold.toml",
        "mapping_conf": config_path / "mapping.toml",
        "integration_conf": config_path / "RIPTiDe.toml",
        "comparison_conf": None,
        "fa_conf": None,
    })
    do_flux_analysis(fa_configs=configs.get("fa_conf"),
                    multi_model_conf=configs.get("model_conf"),
                    gene_data_conf=configs.get("gene_data_conf"),
                    threshold_conf=configs.get("threshold_conf"),
                    mapping_conf=configs.get("mapping_conf"),
                    integration_conf=configs.get("integration_conf"))
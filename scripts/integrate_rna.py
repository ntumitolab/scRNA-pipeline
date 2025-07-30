from pipeGEM.cli._utils import read_configs, do_flux_analysis, run_integration_pipeline, find_threshold, load_gene_data
from pipeGEM.utils import parse_toml_file
import pandas as pd
from pathlib import Path
import shutil
import os
import argparse



if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(description='Integrate scRNAseq data with the human-GEM')
    
    parser.add_argument('-p', '--prefix', 
                        help='Prefix for the input data. e.g., CD4')
    
    args = parser.parse_args()
    prefix = args.prefix
    
    config_path = Path(__file__)/ "../../configs/"
    
    configs = read_configs({
        "gene_data_conf": config_path / f"gene_data_{prefix}.toml",
        "mapping_conf": config_path / "mapping.toml",
        "integration_conf": config_path / "rFASTCORMICS.toml",
    })
    run_integration_pipeline(gene_data_conf=configs.get("gene_data_conf"),
                            model_conf=configs.get("model_conf"),
                            threshold_conf=configs.get("threshold_conf"),
                            mapping_conf=configs.get("mapping_conf"),
                            integration_conf=configs.get("integration_conf"))
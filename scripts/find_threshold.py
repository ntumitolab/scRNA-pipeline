from pipeGEM.cli._utils import read_configs, do_flux_analysis, run_integration_pipeline, find_threshold, load_gene_data
from pipeGEM.utils import parse_toml_file
import pandas as pd
from pathlib import Path
import shutil
import os
import argparse


def duplicate_folder_for_columns(source_folder, column_names, destination_base=None):
    """
    Duplicate a folder for each column in a DataFrame and rename them to column names.
    
    Parameters:
    source_folder (str): Path to the folder to duplicate
    dataframe (pd.DataFrame): DataFrame whose columns will determine folder names
    destination_base (str, optional): Base directory for duplicated folders. 
                                    If None, uses parent directory of source_folder
    """
    
    source_path = Path(source_folder)
    
    # Validate source folder exists
    if not source_path.exists():
        raise FileNotFoundError(f"Source folder '{source_folder}' does not exist")
    
    if not source_path.is_dir():
        raise NotADirectoryError(f"'{source_folder}' is not a directory")
    
    # Set destination base directory
    if destination_base is None:
        destination_base = source_path.parent
    else:
        destination_base = Path(destination_base)
        destination_base.mkdir(parents=True, exist_ok=True)
    
    print(f"Duplicating folder '{source_folder}' for {len(column_names)} columns...")
    
    duplicated_folders = []
    
    for i, column_name in enumerate(column_names):
        
        # Create destination path
        dest_path = destination_base / column_name
        
        # Handle duplicate names by appending index
        counter = 1
        original_dest_path = dest_path
        while dest_path.exists():
            dest_path = Path(str(original_dest_path) + f"_{counter}")
            counter += 1
        
        try:
            # Copy the entire folder
            shutil.copytree(source_path, dest_path)
            duplicated_folders.append(dest_path)
            print(f"  Created: {dest_path}")
            
        except Exception as e:
            print(f"  Error creating {dest_path}: {e}")
    
    print(f"\nSuccessfully duplicated folder {len(duplicated_folders)} times")
    return duplicated_folders


if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(description='Find the rFASTCORMIC thresholds via cpm_th file and duplicates it for every samples')
    
    parser.add_argument('-p', '--prefix', 
                        help='Prefix for the input data. e.g., CD4')
    
    args = parser.parse_args()
    prefix = args.prefix
    
    config_path = Path(__file__)/ "../../configs/"
    configs = read_configs({
        "gene_data_conf": config_path / f"gene_data_{prefix}_th.toml",
        "threshold_conf": config_path / "threshold.toml",
    })
    gene_data_dic = load_gene_data(gene_data_conf=configs.get("gene_data_conf"))
    _ = find_threshold(gene_data_dic, configs.get("threshold_conf"))
    
    
    conf_for_data = parse_toml_file(config_path / f"gene_data_{prefix}.toml")
    data_path = Path(conf_for_data['input']['input_file_path'])
    samples = pd.read_csv(data_path, index_col=0, nrows=1).columns.to_list()
    
    conf_for_th = parse_toml_file(config_path / f"gene_data_{prefix}_th.toml")
    thres = pd.read_csv(Path(conf_for_th['input']['input_file_path']), index_col=0, nrows=1).columns.to_list()
    
    for th_name in thres:
        related_samples = [s for s in samples if all([t in s for t in th_name])]
        duplicate_folder_for_columns(f'./results/threshold/rFASTCORMICS/{th_name}',
                                     related_samples)
import scanpy as sc
import pandas as pd
import seaborn as sns
import argparse
from itertools import product
from functools import reduce
from operator import iand
import matplotlib.pyplot as plt
from matplotlib.pyplot import rc_context
from pipeGEM.utils import parse_toml_file, save_toml_file

from pathlib import Path


def to_adata(file_name, folder_path):
    adata = sc.read_10x_mtx(Path(args.folder_path, file_name))
    adata_meta = pd.read_csv(Path(args.folder_path, f"./{file_name}_meta.csv"), index_col=0)
    adata.obs = adata_meta.copy()
    adata.write_h5ad(Path(args.folder_path, f"./{file_name}.h5"))
    
    return adata


def load_gene_symbol():
    gene_info = pd.read_csv(Path(__file__) / "../../data/gene_symbol", sep='\t', index_col=0)
    gene_map = dict(zip(gene_info['Approved symbol'], gene_info['Ensembl ID(supplied by Ensembl)']))

    gene_info_2 = gene_info.dropna(subset=['Previous symbols'])
    gene_info_2['split_symbol'] = gene_info_2['Previous symbols'].apply(lambda x: x.split(', '))
    gene_info_2 = gene_info_2.explode('split_symbol')

    gene_map.update(dict(zip(gene_info_2['split_symbol'], gene_info_2['Ensembl ID(supplied by Ensembl)'])))

    gene_info_2 = gene_info.dropna(subset=['Alias symbols'])
    gene_info_2['split_symbol'] = gene_info_2['Alias symbols'].apply(lambda x: x.split(', '))
    gene_info_2 = gene_info_2.explode('split_symbol')

    gene_map.update(dict(zip(gene_info_2['split_symbol'], gene_info_2['Ensembl ID(supplied by Ensembl)'])))
    return gene_map


def to_th_data(adata, prefix, gene_map):
    factors =  ['type', 'number',]
    meta_data = adata.obs
    
    all_factors = {factor: list(meta_data[factor].unique()) for factor in factors}
    sers = []

    for fs in product(*tuple(all_factors.values())):
        sels = []
        for i, f in enumerate(fs):
            sel = (adata.obs[factors[i]] == f)
            sels.append(sel)

        sel_sc = adata[reduce(iand, sels)]
        ser = sel_sc.to_df().sum(axis=0)

        ser = ser / ser.sum() * 1e6

        ser.name = '_'.join([str(f) for f in fs])
        sers.append(ser)

    df = pd.DataFrame(sers).T
    df = df.reset_index()
    df['index'] = df['index'].apply(lambda x: gene_map[x] if x in gene_map and pd.notna(gene_map[x]) else x)
    df.index.name = ''
    df = df.groupby('index').sum()
    df = df.rename(columns={c: f"{prefix}_{c}" for c in df.columns})
    return df


def to_cpm_data(adata, prefix, gene_map):
    factors =  ['subtypes', 'type', 'number', 'Phase']
    meta_data = adata.obs
    all_factors = {factor: list(meta_data[factor].unique()) for factor in factors}

    sers = []

    for fs in product(*tuple(all_factors.values())):
        sels = []
        for i, f in enumerate(fs):
            sel = (adata.obs[factors[i]] == f)
            sels.append(sel)

        sel_sc = adata[reduce(iand, sels)]
        ser = sel_sc.to_df().sum(axis=0)
        ser = ser / ser.sum() * 1e6
        ser.name = '_'.join([str(f) for f in fs])
        sers.append(ser)

    df = pd.DataFrame(sers).T
    df = df.reset_index()
    df['index'] = df['index'].apply(lambda x: gene_map[x] if x in gene_map and pd.notna(gene_map[x]) else x)
    df.index.name = ''
    df = df.groupby('index').sum()
    df = df.rename(columns={c: f"{prefix}_{c}" for c in df.columns})
    return df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Process a file with its folder path')
    
    parser.add_argument('-f', '--file_name', 
                       help='Name of the file to process')
    
    parser.add_argument('-d', '--folder_path', 
                        default='./data',
                        help='Path to the folder containing the file')
    
    parser.add_argument('-p', '--prefix', 
                        help='Prefix for the input data. e.g., CD4')
    
    args = parser.parse_args()
    
    # Access the parsed arguments
    file_name = args.file_name
    folder_path = args.folder_path
    prefix = args.prefix
    adata = to_adata(file_name, folder_path)
    
    gene_map = load_gene_symbol()
    
    # for thresholding
    th_df = to_th_data(adata, prefix, gene_map)
    th_df.to_csv(Path(folder_path) / f"{file_name}_th_cpm.csv")
    
    
    # for integration
    cpm_df = to_cpm_data(adata, prefix, gene_map)
    cpm_df.to_csv(Path(folder_path) / f"{file_name}_cpm.csv")
    
    template_folder = Path(__file__) / '../../configs/'
    conf = parse_toml_file((template_folder / 'gene_data_tmpl').with_suffix(".toml"))
    
    conf['input']['input_file_path'] = str((Path(folder_path) / f"{file_name}_th_cpm.csv").absolute().resolve())
    save_toml_file((template_folder / f'gene_data_{prefix}_th').with_suffix(".toml"), conf)
    
    
    conf['input']['input_file_path'] = str((Path(folder_path) / f"{file_name}_cpm.csv").absolute().resolve())
    save_toml_file((template_folder / f'gene_data_{prefix}').with_suffix(".toml"), conf)
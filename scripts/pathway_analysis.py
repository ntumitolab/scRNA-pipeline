from tqdm import tqdm
from pathlib import Path
from ast import literal_eval
from collections import Counter

import json
import seaborn as sns
import matplotlib.pyplot as plt
import cobra
import numpy as np
import pandas as pd

from pipeGEM.analysis.results import ModelScalingResult
from pipeGEM.cli._utils import read_configs, do_flux_analysis, run_integration_pipeline, find_threshold, load_gene_data
from pipeGEM.data import GeneData
from pipeGEM.utils import apply_medium_constraint, parse_toml_file
from pipeGEM.analysis import SamplingAnalysis, PairwiseTestResult
from pipeGEM import Model, load_model, Group

import argparse


def organize_sampling_res(prefix, flux_res_path, sample_list):
    results = []
    all_flux_path = [flux_res_path.format(sample) for sample in sample_list]
    for fn in tqdm(all_flux_path):
        fn = Path(fn)
        if prefix not in fn.stem or not fn.exists():
            continue
        
        res = SamplingAnalysis.load_result(fn / "result/sampling_result/result/flux_df.csv",
                                         result_type="pandas.DataFrame",
                                         key="flux_df")
        t_cell, subtype, treatment, patient, phase = fn.stem.split('_')
        res.add_categorical(t_cell, "t_cell_group")
        res.add_categorical(subtype, "cell_type")
        res.add_categorical(treatment, "treatment")
        res.add_categorical(patient, "patient")
        res.add_categorical(phase, "phase")
        results.append(res)
    return results


def get_diff_res(results, 
                 prefix, 
                 output_folder, 
                 between="treatment", 
                 group_factor="cell_type", 
                 sampling_step=10):
    all_cell_types = set([res.flux_df[group_factor].unique()[0] for res in results])
    all_cell_types = list(all_cell_types)

    for r in results:
        r._result['flux_df'] = r._result['flux_df'].iloc[::sampling_step]

    ag_sampling_res = {ct: SamplingAnalysis.aggregate([res for res in results 
                                                       if res.flux_df[group_factor].unique()[0] == ct]) 
                       for ct in all_cell_types}

    diff_res = {ct: ag.diff_test(between=between) for ct, ag in ag_sampling_res.items()}
    for ct in diff_res:
        diff_res[ct].result_df.to_csv(Path(output_folder) / f"{prefix}_pairwise_comp_stat_{ct}.csv")
    
    return diff_res, ag_sampling_res


def do_pathway_analysis(diff_res, 
                        r_sys, 
                        prefix,
                        output_folder,
                        p_val_thres=0.05, 
                        hedges_thres=0.05):
    hp_results = {}
    for ct in diff_res:
        diff_res[ct]._result['result_df']['sig'] = True
        diff_res[ct].mark_sig(use_default=False, 
                              query=f"adjusted_p_value < {p_val_thres} and abs(hedges) > {hedges_thres}")
        diff_res[ct].annotate(key="pathway", annot_dic=r_sys)
        diff_res[ct].result_df["pathway"] = diff_res[ct].result_df["pathway"].fillna("Artificial reactions")
        hp_results[ct]=diff_res[ct].do_hypergeom_test("pathway")
        path_res = hp_results[ct].result_df.copy().reset_index().rename(columns={'index': "Pathway"})
        path_res.to_csv(Path(output_folder) / f"{prefix}_pathway_analysis_{ct}.csv")
    return hp_results


def plot_hp_res(hp_results, 
                fig_output_folder, 
                prefix, 
                file_ext="png", 
                factor='cell type',
                dpi=450):
    all_path_res = []

    for ct in hp_results:
        path_res = hp_results[ct].result_df.copy().reset_index().rename(columns={'index': "Pathway"})
        path_res[factor] = ct
        path_res['-log10(padj)'] = -np.log10(path_res['padj'])
        all_path_res.append(path_res)
        
    path_res_all = pd.concat(all_path_res, axis=0)
    sq_data = pd.pivot_table(path_res_all, columns=factor, index='Pathway', values='-log10(padj)',)
    
    fig, ax = plt.subplots(figsize=(12, 30))
    sns.heatmap(data=sq_data, ax=ax, vmin=0, vmax=2)
    plt.tight_layout()
    plt.savefig(Path(fig_output_folder) / f"{prefix}_pathway_analysis.{file_ext}", dpi=dpi)
    

def plot_flux_dist(ag_sampling_res, 
                   fig_output_folder, 
                   prefix, 
                   rxn_ids="OXPHOS", 
                   comp_factor="treatment",
                   file_ext="png",
                   kind="violin",
                   dpi=450):
    rename_col = {"MAR06921": "Complex I", "MAR06911": "Complex II", "MAR06918": "Complex III", "MAR06914": "Complex IV", "MAR06916": "Complex V"}
    to_rename = True if rxn_ids == "OXPHOS" else False
    
    for ct in ag_sampling_res:
        rxn_ids = ["MAR06921", "MAR06911", "MAR06918", "MAR06914", "MAR06916"] if rxn_ids == "OXPHOS" else rxn_ids
        flux_df = ag_sampling_res[ct].flux_df[rxn_ids + [comp_factor]]
        if to_rename:
            flux_df = flux_df.rename(columns=rename_col)
        flux_df = flux_df.melt(id_vars=comp_factor, var_name='rxn_ids', value_name="Flux")

        sns.catplot(flux_df,
                    col='rxn_ids',
                    y='Flux',
                    x=comp_factor,
                    hue=comp_factor,
                    kind=kind,
                    dodge=False,
                    sharey=False
                   )

        plt.savefig(Path(fig_output_folder) / f'{prefix}_{ct}.{file_ext}', dpi=dpi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Perform pathway analysis')
    
    parser.add_argument('-p', '--prefix', 
                        help='Prefix for the input data (e.g., "CD4"). Only fluxes with this prefix will be analyzed.')
    
    parser.add_argument('-v', '--visualize', 
                        action='store_true',
                        help='Draw figures for the results if set')
    
    args = parser.parse_args()
    prefix = args.prefix
    
    config_path = Path(__file__) / "../../configs/"
    conf_for_flux = parse_toml_file(config_path / f"RIPTiDe.toml")
    with open(Path(__file__) / "../../data/r_sys.json", "r+") as f:
        r_sys = json.load(f)
    
    conf_for_path_analysis = parse_toml_file(config_path / f"flux_investigation.toml")
    Path(conf_for_path_analysis['table_saved_folder']).mkdir(exist_ok=True, parents=True)
    
    data_conf = parse_toml_file(config_path / f"gene_data_{prefix}.toml")
    sample_list = pd.read_csv(data_conf["input"]['input_file_path'], 
                              sep=data_conf["input"].get('sep', ','),
                              index_col=data_conf["input"].get('index_col', 0)).columns.to_list()

    print(f"Found {len(sample_list)} in data")
    results = organize_sampling_res(prefix=prefix, 
                                    flux_res_path=conf_for_flux['saved_path'],
                                    sample_list=sample_list)
    diff_res, ag_sampling_res = get_diff_res(results, 
                                             prefix=prefix, 
                                             between=conf_for_path_analysis['factor_to_compare'],
                                             group_factor=conf_for_path_analysis['factor_to_sep'],
                                             sampling_step=conf_for_path_analysis['flux_analysis']['sampling_step'],
                                             output_folder=conf_for_path_analysis['table_saved_folder'])
    hp_res = do_pathway_analysis(diff_res, 
                                 r_sys,
                                 prefix=prefix,
                                 output_folder=conf_for_path_analysis['table_saved_folder'],
                                 **conf_for_path_analysis['pathway_analysis'])
    
    if args.visualize:
        Path(conf_for_path_analysis['flux_visualization']['fig_output_folder']).mkdir(exist_ok=True, parents=True)
        Path(conf_for_path_analysis['pathway_analysis_visualization']['fig_output_folder']).mkdir(exist_ok=True, parents=True)
        
        plot_flux_dist(ag_sampling_res, 
                       prefix=prefix,
                       comp_factor=conf_for_path_analysis['factor_to_compare'],
                       **conf_for_path_analysis['flux_visualization'])
        
        
        plot_hp_res(hp_results=hp_res, 
                    prefix=prefix, 
                    factor=conf_for_path_analysis['factor_to_sep'],
                    **conf_for_path_analysis['pathway_analysis_visualization'])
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
import pint

from pipeGEM.analysis.results import ModelScalingResult
from pipeGEM.cli._utils import read_configs, do_flux_analysis, run_integration_pipeline, find_threshold, load_gene_data
from pipeGEM.data import GeneData
from pipeGEM.utils import apply_medium_constraint, save_model
from pipeGEM.analysis import SamplingAnalysis, PairwiseTestResult
from pipeGEM import Model, load_model, Group
import argparse


def conv_to_flux(val):
    _u = pint.UnitRegistry()
    a = val * _u.pmol / _u.min / (3e5 * 200 * _u.pg)
    return a.to('mmol/hr/g').magnitude

def calc_bounds(data, cond=['OTX', 'Mock'], std_n=3):
    ocr_types = ['Basal', 'ATP_production']
    bas_ocr, atp_ocr = 'MAR04898', 'MAR06916'
    
    avg = data.drop(columns=['Sample']).groupby(['Group', 'Measurement']).mean().to_dict()['Value']
    std = data.drop(columns=['Sample']).groupby(['Group', 'Measurement']).std().to_dict()['Value']
    
    fluxes = {}
    for c in cond:
        fluxes[c] = {bas_ocr: (conv_to_flux(avg[(c, ocr_types[0])] - std[(c, ocr_types[0])] * std_n),
                               conv_to_flux(avg[(c, ocr_types[0])] + std[(c, ocr_types[0])] * std_n)),
                    atp_ocr: (conv_to_flux(avg[(c, ocr_types[1])] - std[(c, ocr_types[1])] * std_n),
                               conv_to_flux(avg[(c, ocr_types[1])] + std[(c, ocr_types[1])] * std_n))}    
    return fluxes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Integrate seahorse OCR with the human-GEM')
    
    parser.add_argument('-i', '--input', default="./data/Seahorse_TsaiLab.xlsx",
                        help='input path to the seahorse data (excel file)')
    
    args = parser.parse_args()
    input_file_path = args.input
    ocr = pd.read_excel(input_file_path)
    
    fluxes = calc_bounds(ocr)
    
    mods = {}
    for mod in tqdm(Path("./results/gene_data_integration/rFASTCORMICS/").iterdir()):
        mods[mod.stem] = load_model(mod / "result/fastcore_result/result/result_model.json")
        
    rescaling_result = ModelScalingResult.load("./results/rescaling_hams_fa/")
    revert_mods = {k: rescaling_result.reverse_scaling(v) for k, v in mods.items()}
    
    saved_model_path = Path('./results/gene_data_integration/ocr_constrained')
    saved_model_path.mkdir(parent=True, exist_ok=True)
    
    for lab, model in tqdm(revert_mods.items()):
        if 'OTX' in lab:
            bounds = fluxes['OTX']
        elif 'Mock' in lab:
            bounds = fluxes['Mock']
        else:
            raise ValueError()

        for r, b in bounds.items():
            revert_mods[lab].reactions.get_by_id(r).bounds = b
        save_model(revert_mods[lab], saved_model_path / f"{lab}.json")
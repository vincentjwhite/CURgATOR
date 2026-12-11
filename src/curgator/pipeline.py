#!/usr/bin/env python
# coding: utf-8

import os
import io
import shutil
import numpy as np
import pandas as pd
from curgator import standardize
from curgator import featurize
from curgator import fingerprints

from curgator.io_utils import write_summary, zip_output

def format_summary(summary):
    lines = []

    for s in summary:
        lines.append(f"Step {s['step']} - {s['stage']}")
        lines.append(f"Input Data (Compounds):    {s.get('input', 'NA')}")
        lines.append(f"Removed Data (Compounds):  {s['removed']}")
        lines.append(f"Retained Data (Compounds): {s['retained']}")
        lines.append("")

    return "\n".join(lines)

def run_pipeline_from_csv(input_csv, output_dir: str, job_id: str, selected_fps_list=None):
    try:
        source = io.BytesIO(input_csv) if isinstance(input_csv, (bytes, bytearray)) else input_csv
        df = pd.read_csv(source, encoding="utf-8", low_memory=False) 
    except Exception as e:
        raise ValueError(f"Failed to read input .CSV: {e}")
    return run_pipeline(df, output_dir, job_id, selected_fps_list=selected_fps_list)

def run_pipeline(df: pd.DataFrame, output_dir: str, job_id: str, selected_fps_list=None):

    final_dir = os.path.join(output_dir, job_id)
    os.makedirs(final_dir, exist_ok=True)

    summary = []
    # -----------------------
    # Stage 0: Conferring Common labels
    # -----------------------
    add_cols = [
        "Name",
        "NP Flag",
        "Chemical Class",
        "Chemical Subclass",
        "Chemical Super Class",
        "Direct Parent Classification",
        "NP Pathway",
        "NP Super Class",
        "NP Class",
        "DOI(s)",
        "Organism(s)",
        "PubChem ID",
        "COCONUT ID",
        "ChEMBL ID",
        "Source",
        "Standard Isomeric SMILES",
        "Standard InChI",
        "Standard InChI Key",
        "Fixed-H InChI",
        "Fixed-H InChI Key",
        "Molecular Formula",
        "Molecular Weight",
        "Total Atom Count",
        "Heavy Atom Count",
        "Rotatable Bond Count",
        "Chiral Center Count",
        "Aromatic Ring Count",
        "Hydrogen Bond Acceptors",
        "Hydrogen Bond Donors",
        "Fraction sp3 C",
        "AlogP",
        "QED Likeness",
        "Ro5 Violations",
        "Topological Polar Surface Area",
        "Murcko Scaffold",
        "Formal Charge",
        "Stereochemistry Flag"
    ]

    string_cols = {
        "Name",
        "NP Flag",
        "Chemical Class",
        "Chemical Subclass",
        "Chemical Super Class",
        "Direct Parent Classification",
        "NP Pathway",
        "NP Super Class",
        "NP Class",
        "DOI(s)",
        "Organism(s)",
        "PubChem ID",
        "COCONUT ID",
        "ChEMBL ID",
        "Source",
        "Standard Isomeric SMILES",
        "Standard InChI",
        "Standard InChI Key",
        "Fixed-H InChI",
        "Fixed-H InChI Key",
        "Molecular Formula",
        "Murcko Scaffold",
        "Stereochemistry Flag"
    }
     
    float_cols = {
        "Molecular Weight",
        "Total Atom Count",
        "Heavy Atom Count",
        "Rotatable Bond Count",
        "Chiral Center Count",
        "Aromatic Ring Count",
        "Hydrogen Bond Acceptors",
        "Hydrogen Bond Donors",
        "Fraction sp3 C",
        "AlogP",
        "QED Likeness",
        "Ro5 Violations",
        "Topological Polar Surface Area",
        "Formal Charge"
    }
 
    for col in add_cols:
        if col not in df.columns:
            if col in string_cols:
                df[col] = pd.Series(pd.NA, index=df.index, dtype="string")
            elif col in float_cols:
                df[col] = pd.Series(np.nan, index=df.index, dtype="float32")
            else:
                df[col] = pd.NA

    for col in string_cols:
        if col in df.columns:
            df[col] = df[col].astype("string")
    
    for col in float_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").astype("float32")
     
    new_col_order = [
        'Source', 'COCONUT ID', 'ChEMBL ID', 'PubChem ID', 'SMILES String', 'InChI', 'InChI Key',
        'Standard Isomeric SMILES', 'Standard InChI', 'Standard InChI Key', 'Fixed-H InChI', 'Fixed-H InChI Key',
        'Name', 'Molecular Formula', 'Molecular Weight', 'Total Atom Count', 'Heavy Atom Count', 'Rotatable Bond Count',
        'Chiral Center Count', 'Aromatic Ring Count', 'Hydrogen Bond Acceptors', 'Hydrogen Bond Donors', 'Fraction sp3 C',
        'AlogP', 'QED Likeness', 'Ro5 Violations', 'Topological Polar Surface Area', 'Murcko Scaffold', 'Formal Charge',
        'NP Flag', 'Stereochemistry Flag', 'Chemical Class', 'Chemical Subclass', 'Chemical Super Class',
        'Direct Parent Classification', 'NP Pathway', 'NP Super Class', 'NP Class', 'Organism(s)', 'DOI(s)'
    ]
     
    df = df[new_col_order]

    # -----------------------
    # Stage 1: Missing Identifiers (Both InChI and SMILES required)
    # -----------------------
    df_out1, df_removed1 = standardize.filter_missing_identifiers(df)
    df_removed1.to_csv(os.path.join(final_dir, "Step 1B - Output - removed_compounds_missing_inchi_or_smiles.csv"), index=False, encoding="utf-8")
    df_out1.to_csv(os.path.join(final_dir, "Step 1A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_input = len(df)
    len_removed1 = len(df_removed1)
    len_output1 = len(df_out1)
    summary.append({
        "step": 1,
        "stage": "Removal of Compounds Missing InChI or SMILES",
        "input": len_input,
        "removed": len_removed1,
        "retained": len_output1
    })

    del df_removed1

    # -----------------------
    # Stage 2: Deduplication
    # -----------------------
    df_out2, df_removed2 = standardize.deduplicate_by_inchi(df_out1, dedup=1)
    df_removed2.to_csv(os.path.join(final_dir, "Step 2B - Output - removed_coumpounds_pre_std_duplicated_inchi.csv"), index=False, encoding="utf-8")
    df_out2.to_csv(os.path.join(final_dir, "Step 2A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_removed2 = len(df_removed2)
    len_output2 = len(df_out2)
    summary.append({
        "step": 2,
        "stage": "Pre-Standardization Deduplication",
        "input": len_output1,
        "removed": len_removed2,
        "retained": len_output2
    })

    del df_out1

    # -----------------------
    # Stage 3: Structural filter
    # -----------------------
    df_out3, df_removed3 = standardize.structural_complexity_filter(df_out2)
    df_removed3.to_csv(os.path.join(final_dir, "Step 3B - Output - removed_coumpounds_pre_std_struct_filt.csv"), index=False, encoding="utf-8")
    df_out3.to_csv(os.path.join(final_dir, "Step 3A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_removed3 = len(df_removed3)
    len_output3 = len(df_out3)
    summary.append({
        "step": 3,
        "stage": "Pre-Standardization Structural Complexity Filter",
        "input": len_output2,
        "removed": len_removed3,
        "retained": len_output3
    })

    del df_out2
    del df_removed3

    # -----------------------
    # Stage 4: Standardization
    # -----------------------
    df_out4, df_removed4 = standardize.standardize_dataset(df_out3)
    df_removed4.to_csv(os.path.join(final_dir, "Step 4B - Output - removed_coumpounds_failed_std.csv"), index=False, encoding="utf-8")
    df_out4.to_csv(os.path.join(final_dir, "Step 4A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_removed4 = len(df_removed4)
    len_output4 = len(df_out4)
    summary.append({
        "step": 4,
        "stage": "Standardization",
        "input": len_output3,
        "removed": len_removed4,
        "retained": len_output4
    })

    del df_out3
    del df_removed4

    # -----------------------
    # Stage 5: Dedup after standardization
    # -----------------------
    df_out5, df_removed5 = standardize.deduplicate_by_inchi(df_out4, dedup=2)
    df_removed5.to_csv(os.path.join(final_dir, "Step 5B - Output - removed_coumpounds_post_std_duplicated_inchi.csv"), index=False, encoding="utf-8")
    df_out5.to_csv(os.path.join(final_dir, "Step 5A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_removed5 = len(df_removed5)
    len_output5 = len(df_out5)
    summary.append({
        "step": 5,
        "stage": "Post-Standardization Deduplication",
        "input": len_output4,
        "removed": len_removed5,
        "retained": len_output5
    })

    del df_out4

    # -----------------------
    # Stage 6: Structural filter again
    # -----------------------
    df_out6, df_removed6 = standardize.structural_complexity_filter(df_out5, inchi_col="Fixed-H InChI")
    df_removed6.to_csv(os.path.join(final_dir, "Step 6B - Output - removed_coumpounds_post_std_struct_filt.csv"), index=False, encoding="utf-8")
    df_out6.to_csv(os.path.join(final_dir, "Step 6A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_removed6 = len(df_removed6)
    len_output6 = len(df_out6)
    summary.append({
        "step": 6,
        "stage": "Post-Standardization Structural Complexity Filter",
        "input": len_output5,
        "removed": len_removed6,
        "retained": len_output6
    })

    del df_out5
    del df_removed6

    # -----------------------
    # Stage 7: Featurization
    # -----------------------   
    df_out7, df_removed7 = featurize.featurize_rdkit(df_out6)
    df_removed7.to_csv(os.path.join(final_dir, "Step 7B - Output - removed_coumpounds_failed_rdkit_featurization.csv"), index=False, encoding="utf-8")
    df_out7.to_csv(os.path.join(final_dir, "Step 7A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_removed7 = len(df_removed7)
    len_output7 = len(df_out7)
    summary.append({
        "step": 7,
        "stage": "RDKit Physiochemical Feature Calculation",
        "input": len_output6,
        "removed": len_removed7,
        "retained": len_output7
    })

    del df_out6
    del df_removed7

    # -----------------------
    # Stage 8: Extreme Filter
    # -----------------------
    df_out8, df_removed8 = featurize.filter_extreme_compounds(df_out7, inchi_col="Fixed-H InChI")
    df_removed8.to_csv(os.path.join(final_dir, "Step 8B - Output - removed_coumpounds_extremes.csv"), index=False, encoding="utf-8")
    df_out8.to_csv(os.path.join(final_dir, "Step 8A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")

    len_removed8 = len(df_removed8)
    len_output8 = len(df_out8)
    summary.append({
        "step": 8,
        "stage": "Extreme Compound Filter",
        "input": len_output7,
        "removed": len_removed8,
        "retained": len_output8
    })

    del df_out7
    del df_removed8

    # -----------------------
    # Stage 9: Fingerprint Generation
    # -----------------------
    step9_dir = os.path.join(final_dir, "Step 9 - Output")
    os.makedirs(step9_dir, exist_ok=True)
    rawh5_dir = os.path.join(step9_dir, "Step 9 - Output - raw h5 files")
    os.makedirs(rawh5_dir, exist_ok=True)
    filteredh5_dir = os.path.join(step9_dir, "Step 9 - Output - filtered h5 files")
    os.makedirs(filteredh5_dir, exist_ok=True)

    all_failed = fingerprints.generate_fps(df_out8, output_dir=rawh5_dir, selected_fps_list=selected_fps_list)
    df_out9, df_removed9 = fingerprints.fp_meta_filter(df_out8, all_failed, inchi_col="Fixed-H InChI")
    fingerprints.fp_h5_filter(all_failed, input_dir=rawh5_dir, output_dir=filteredh5_dir, selected_fps_list=selected_fps_list)

    reference_fp = selected_fps_list[0] if selected_fps_list else "ecfp4_binary"
    reference_h5 = os.path.join(filteredh5_dir, f"{reference_fp}_filtered.h5")
    df_out9_aligned = fingerprints.align_metadata_to_h5(df_out9, reference_h5, inchi_col="Fixed-H InChI")
    fingerprints.validate_h5_alignment(df_out9_aligned, filteredh5_dir, selected_fps_list, inchi_col="Fixed-H InChI")
    
    df_out9_aligned.to_csv(os.path.join(final_dir, "Step 9A - Output - intermediate_dataset.csv"), index=False, encoding="utf-8")
    df_removed9.to_csv(os.path.join(final_dir, "Step 9B - Output - removed_compounds_failed_incomplete_fps_set.csv"), index=False, encoding="utf-8")

    len_removed9 = len(df_removed9)
    len_output9 = len(df_out9)
    summary.append({
        "step": 9,
        "stage": "Fingerprint Set Generation",
        "input": len_output8,
        "removed": len_removed9,
        "retained": len_output9
    })

    del df_out8
    del df_out9
    del df_removed9

    # -----------------------
    # Stage 10: Restore Provenance
    # -----------------------
    df_out10A = featurize.provenance_restore(df_out9_aligned, df_removed2, dedup=1)
    df_out10B = featurize.provenance_restore(df_out10A, df_removed5, dedup=2)
    
    df_out10B.to_csv(os.path.join(final_dir, "Step 10 - Output - final_processed_dataset.csv"), index=False, encoding="utf-8")

    len_df_out9_aligned = len(df_out9_aligned)
    len_output10B = len(df_out10B)
    summary.append({
        "step": 10,
        "stage": "Provenance Restoration",
        "input": len_df_out9_aligned,
        "removed": 0,
        "retained": len_output10B
    })

    del df_out9_aligned
    del df_removed2
    del df_removed5
    del df_out10A
    del df_out10B

    write_summary(os.path.join(final_dir, "pipeline_summary.txt"), format_summary(summary))
    zip_dir = zip_output(final_dir, zip_name=os.path.join(output_dir, f"{job_id}.zip"))

    if os.path.isfile(zip_dir):
        shutil.rmtree(final_dir)

    return zip_dir
#!/usr/bin/env python
# coding: utf-8

import os
import h5py
import numpy as np
import pandas as pd
import rdkit

from tqdm import tqdm
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors
from mapchiral.mapchiral import encode

RDLogger.DisableLog("rdApp.*")

def generate_fps(df, output_dir, selected_fps_list, inchi_col="Fixed-H InChI"):

    failed_list = []
 
    if "ecfp4_binary" in selected_fps_list:
        failed_list.append(ecfp4_binary(df, output_dir, inchi_col=inchi_col))
     
    if "ecfp4_count" in selected_fps_list:
        failed_list.append(ecfp4_count(df, output_dir, inchi_col=inchi_col))
     
    if "ecfp6_binary" in selected_fps_list:
        failed_list.append(ecfp6_binary(df, output_dir, inchi_col=inchi_col))
     
    if "ecfp6_count" in selected_fps_list:
        failed_list.append(ecfp6_count(df, output_dir, inchi_col=inchi_col))
     
    if "ap_binary" in selected_fps_list:
        failed_list.append(ap_binary(df, output_dir, inchi_col=inchi_col))
     
    if "ap_count" in selected_fps_list:
        failed_list.append(ap_count(df, output_dir, inchi_col=inchi_col))
     
    if "map4c" in selected_fps_list:
        failed_list.append(map4c(df, output_dir, inchi_col=inchi_col))
     
    if "map6c" in selected_fps_list:
        failed_list.append(map6c(df, output_dir, inchi_col=inchi_col))
     
    failed_fps_generation = pd.concat(failed_list, ignore_index=True).drop_duplicates(
        subset=inchi_col
    ) if failed_list else pd.DataFrame(columns=[inchi_col])
     
    return failed_fps_generation

def ecfp4_binary(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "ecfp4_binary.h5"), "ecfp4_binary", inchi_col=inchi_col)

def ecfp4_count(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "ecfp4_count.h5"), "ecfp4_count", inchi_col=inchi_col)

def ecfp6_binary(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "ecfp6_binary.h5"), "ecfp6_binary", inchi_col=inchi_col)

def ecfp6_count(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "ecfp6_count.h5"), "ecfp6_count", inchi_col=inchi_col)

def ap_binary(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "ap_binary.h5"), "ap_binary", inchi_col=inchi_col)

def ap_count(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "ap_count.h5"), "ap_count", inchi_col=inchi_col)

def map4c(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "map4c.h5"), "map4c", inchi_col=inchi_col)

def map6c(df, output_dir, inchi_col="Fixed-H InChI"):
    return fps_core(df, os.path.join(output_dir, "map6c.h5"), "map6c", inchi_col=inchi_col)

def fps_core(
    df,
    output_dir,
    fp_type,
    n_bits=2048,
    inchi_col="Fixed-H InChI"
):
    fps = []
    success_rows = []
    failed_rows = []

    smiles_list = df["Standard Isomeric SMILES"].astype(str).tolist()
    inchi_list  = df[inchi_col].astype(str).tolist()

    for smi, inchi in tqdm(zip(smiles_list, inchi_list), total=len(smiles_list), desc=f"Generating {fp_type} fingerprints"):
        arr = None

        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            failed_rows.append({"Standard Isomeric SMILES": smi, inchi_col: inchi})
            continue

        try:
            if fp_type == "ecfp4_binary":
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=n_bits, useChirality=True)

            elif fp_type == "ecfp4_count":
                fp = AllChem.GetMorganFingerprint(mol, radius=2, useChirality=True)

            elif fp_type == "ecfp6_binary":
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=3, nBits=n_bits, useChirality=True)

            elif fp_type == "ecfp6_count":
                fp = AllChem.GetMorganFingerprint(mol, radius=3)

            elif fp_type == "ap_binary":
                fp = rdMolDescriptors.GetHashedAtomPairFingerprintAsBitVect(mol, nBits=n_bits, includeChirality=True)

            elif fp_type == "ap_count":
                fp = rdMolDescriptors.GetHashedAtomPairFingerprint(mol, includeChirality=True)

            elif fp_type == "map4c":
                fp = encode(mol, max_radius=2, n_permutations=n_bits, mapping=False)
                arr = np.asarray(fp, dtype=np.uint8)

            elif fp_type == "map6c":
                fp = encode(mol, max_radius=3, n_permutations=n_bits, mapping=False)
                arr = np.asarray(fp, dtype=np.uint8)
            else:
                raise ValueError("Invalid fp_type")

            if fp_type not in ["map4c", "map6c"]:
                arr = np.zeros(n_bits, dtype=np.uint8)

                if fp_type in ["ecfp4_count", "ecfp6_count", "ap_count"]:
                    for k, v in fp.GetNonzeroElements().items():
                        arr[k % n_bits] += min(v, 255)
                        arr[k % n_bits] = min(arr[k % n_bits], 255)
                else:
                    DataStructs.ConvertToNumpyArray(fp, arr)

        except Exception:
            arr = None

        if arr is None:
            failed_rows.append({"Standard Isomeric SMILES": smi, inchi_col: inchi})
            continue        
        else:
            fps.append(arr)
            success_rows.append({"Standard Isomeric SMILES": smi, inchi_col: inchi})

            del arr
            del fp

    success_df = pd.DataFrame(success_rows)
    failed_df = pd.DataFrame(failed_rows, columns=["Standard Isomeric SMILES", inchi_col]).fillna(pd.NA)

    del success_rows
    del failed_rows

    if fps:
        fp_array = np.vstack(fps).astype(np.uint8)
    else:
        fp_array = np.empty((0, n_bits), dtype=np.uint8)

    del fps

    str_dt = h5py.string_dtype(encoding="utf-8")
    with h5py.File(output_dir, "w") as f:
        f.create_dataset("fingerprints", data=fp_array, compression="gzip")
        f.create_dataset("smiles", data=np.array(success_df["Standard Isomeric SMILES"], dtype=str_dt))
        f.create_dataset("inchi", data=np.array(success_df[inchi_col], dtype=str_dt))

    del fp_array
    del success_df

    return failed_df

def fp_meta_filter(df, failed_df, inchi_col="Fixed-H InChI"):
    failed_set = set(failed_df[inchi_col].dropna())

    is_failed = df[inchi_col].isin(failed_set)

    filtered_df = df[~is_failed].reset_index(drop=True)
    removed_df = df[is_failed].reset_index(drop=True)

    return filtered_df, removed_df

def fp_h5_filter(failed_df, input_dir, output_dir, selected_fps_list, inchi_col="Fixed-H InChI"):
    mapping = {
        "ecfp4_binary": "ecfp4_binary.h5",
        "ecfp4_count": "ecfp4_count.h5",
        "ecfp6_binary": "ecfp6_binary.h5",
        "ecfp6_count": "ecfp6_count.h5",
        "ap_binary": "ap_binary.h5",
        "ap_count": "ap_count.h5",
        "map4c": "map4c.h5",
        "map6c": "map6c.h5"
    }
        
    h5_files = [mapping[x] for x in selected_fps_list]

    failed_set = set(failed_df[inchi_col])

    for file in h5_files:
        with h5py.File(os.path.join(input_dir, file), "r") as f:
            inchi = f["inchi"][:]
            smiles = f["smiles"][:]
            fps = f["fingerprints"][:]

        # Decode if needed
        inchi = np.array([
            x.decode("utf-8") if isinstance(x, bytes) else x
            for x in inchi
        ])

        keep_mask = np.array([x not in failed_set for x in inchi])

        inchi_f = inchi[keep_mask]
        smiles_f = smiles[keep_mask]
        fps_f = fps[keep_mask]

        # Write clean filtered file
        str_dt = h5py.string_dtype(encoding="utf-8")
        
        filtered_name = file.replace(".h5", "_filtered.h5")
        with h5py.File(os.path.join(output_dir, filtered_name), "w") as f:
            f.create_dataset("fingerprints", data=fps_f, compression="gzip")
            f.create_dataset("smiles", data=np.array(smiles_f, dtype=str_dt))
            f.create_dataset("inchi", data=np.array(inchi_f, dtype=str_dt))
            
    return

def align_metadata_to_h5(df, h5_path, inchi_col="Fixed-H InChI"):
    """
    Reorders metadata dataframe to match H5 inchi order exactly.
    """
    with h5py.File(h5_path, "r") as f:
        h5_inchi = np.array(f["inchi"][:], dtype=str)

    meta = df.copy()
    meta[inchi_col] = meta[inchi_col].astype(str)

    meta_index = {
        inchi: i
        for i, inchi in enumerate(meta[inchi_col])
    }

    ordered_indices = [meta_index[i] for i in h5_inchi]
    aligned_df = meta.iloc[ordered_indices].reset_index(drop=True)

    return aligned_df

def validate_h5_alignment(df, h5_dir, selected_fps_list, inchi_col="Fixed-H InChI"):
    """
    Confirms all H5 files align perfectly with metadata dataframe.
    """
    mapping = {
        "ecfp4_binary": "ecfp4_binary_filtered.h5",
        "ecfp4_count": "ecfp4_count_filtered.h5",
        "ecfp6_binary": "ecfp6_binary_filtered.h5",
        "ecfp6_count": "ecfp6_count_filtered.h5",
        "ap_binary": "ap_binary_filtered.h5",
        "ap_count": "ap_count_filtered.h5",
        "map4c": "map4c_filtered.h5",
        "map6c": "map6c_filtered.h5"
    }

    h5_files = [mapping[x] for x in selected_fps_list]

    meta_inchi = df[inchi_col].astype(str).values
    meta_set = set(meta_inchi)

    for file in h5_files:
        path = os.path.join(h5_dir, file)

        with h5py.File(path, "r") as f:
            h5_inchi = np.array(f["inchi"][:], dtype=str)

        if len(h5_inchi) != len(meta_inchi):
            raise ValueError(f"{file}: length mismatch")

        h5_set = set(h5_inchi)

        if meta_set != h5_set:
            raise ValueError(f"{file}: InChI set mismatch")

        if not np.array_equal(h5_inchi, meta_inchi):
            raise ValueError(f"{file}: order mismatch")

    return
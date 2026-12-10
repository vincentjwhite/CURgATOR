#!/usr/bin/env python
# coding: utf-8

# Import Tools
import pandas as pd
import rdkit
import os 
import random

from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit import RDLogger
from tqdm import tqdm

def filter_missing_identifiers(df: pd.DataFrame, inchi_col="InChI", smiles_col="SMILES String"):
    """
    Requires both InChI and SMILES String to be present and non-empty.
    - InChI is mandatory for pre-standardization identity and deduplication.
    - SMILES String is mandatory to preserve exact isolated tautomers during graph building.
    
    Any row missing either identifier is removed.
    """
    has_inchi = df[inchi_col].notna() & (df[inchi_col].astype(str).str.strip() != "")
    has_smiles = df[smiles_col].notna() & (df[smiles_col].astype(str).str.strip() != "")

    valid_mask = has_inchi & has_smiles

    clean_df = df[valid_mask].reset_index(drop=True)
    missing_df = df[~valid_mask].copy()

    return clean_df, missing_df

def deduplicate_by_inchi(df: pd.DataFrame, dedup):
    if dedup == 1:
        dedup_df = df.drop_duplicates(subset="InChI", keep="first").reset_index(drop=True)
        duplicate_df = df[df.duplicated(subset="InChI", keep="first")].copy()

    elif dedup == 2:
        # Deduplicate using Fixed-H InChI to strictly preserve isolated tautomers
        dedup_df = df.drop_duplicates(subset="Fixed-H InChI", keep="first").reset_index(drop=True)
        duplicate_df = df[df.duplicated(subset="Fixed-H InChI", keep="first")].copy()

    return dedup_df, duplicate_df


def structural_complexity_filter(df, inchi_col="InChI"):
    """
    Filters molecules based on structural validity rules.
    Uses pre-extracted Python list iteration for maximum speed across 800k+ rows.

    Returns:
    - filtered_df: molecules passing filters
    - removed_df: molecules failing filters
    """
    keep_idx = []
    remove_idx = []

    # Extract column as a raw Python list (bypasses all namedtuple/DataFrame lookup overhead)
    inchi_list = df[inchi_col].tolist()

    for idx, inchi_val in enumerate(tqdm(inchi_list, total=len(inchi_list), desc="Applying structural complexity filter")):
        try:
            if not isinstance(inchi_val, str) or not inchi_val.strip():
                remove_idx.append(idx)
                continue

            mol = Chem.inchi.MolFromInchi(inchi_val)
            if mol is None:
                remove_idx.append(idx)
                continue

            heavy_atoms = rdMolDescriptors.CalcNumHeavyAtoms(mol)
            has_carbon = any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())

            if heavy_atoms > 3 and has_carbon:
                keep_idx.append(idx)
            else:
                remove_idx.append(idx)

        except Exception:
            remove_idx.append(idx)

    filtered_df = df.iloc[keep_idx].reset_index(drop=True)
    removed_df = df.iloc[remove_idx].copy()

    return filtered_df, removed_df

def standardize_mol(mol):
    """
    Applies RDKit standardization pipeline to a molecule.
    Returns standardized mol or None.
    """
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(mol)

        LFC = rdMolStandardize.LargestFragmentChooser()
        normalizer = rdMolStandardize.Normalizer()
        neutralizer = rdMolStandardize.Uncharger()

        mol = LFC.choose(mol)
        mol = normalizer.normalize(mol)
        mol = neutralizer.uncharge(mol)

        Chem.SanitizeMol(mol)

        return mol

    except Exception:
        return None

def mol_to_representations(mol):
    """
    Converts standardized mol into Standard Isomeric SMILES, Standard InChI,
    Fixed-H InChI, associated InChIKeys, and stereochemistry flag.
    """
    if mol is None:
        return None, None, None, None, None, None
    try:
        smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        
        # 1. Standard InChI (IUPAC Standard InChI=1S/...)
        std_inchi_str = inchi.MolToInchi(mol)
        std_inchi_key = inchi.InchiToInchiKey(std_inchi_str)
        
        # 2. Fixed-H InChI (Non-Standard InChI=1/.../f... with exact tautomer locks)
        fixed_inchi_str = inchi.MolToInchi(mol, options="-FixedH")
        fixed_inchi_key = inchi.InchiToInchiKey(fixed_inchi_str)
        
        # 3. Stereochemistry Flag: 0 = none, 1 = partial, 2 = fully defined
        total_centers = rdMolDescriptors.CalcNumAtomStereoCenters(mol)
        defined_centers = len(Chem.FindMolChiralCenters(mol, includeUnassigned=False))
        if total_centers == 0:
            stereo_flag = 0
        elif defined_centers < total_centers:
            stereo_flag = 1
        else:
            stereo_flag = 2

        return smiles, std_inchi_str, std_inchi_key, fixed_inchi_str, fixed_inchi_key, stereo_flag

    except Exception:
        return None, None, None, None, None, None

def standardize_dataset(df, smiles_col="SMILES String", inchi_col="InChI"):
    """
    Full dataset standardization pipeline.
    Builds the Mol graph from SMILES String to lock amide/tautomer states,
    then generates both Fixed-H InChI (internal primary key) and Standard InChI.
    """
    std_smiles = []
    std_inchi = []
    std_inchi_key = []
    fixed_inchi = []
    fixed_inchi_key = []
    stereo_flag = []
    failed_idx = []

    smi_list = df[smiles_col].tolist()

    for idx, orig_smi in enumerate(tqdm(smi_list, total=len(smi_list), desc="Standardizing dataset")):
        try:
            if not isinstance(orig_smi, str) or not orig_smi.strip():
                raise ValueError("Missing or invalid SMILES string.")

            mol = Chem.MolFromSmiles(orig_smi.strip())
            if mol is None:
                raise ValueError("RDKit failed to parse SMILES.")

            # Desalt, uncharge, neutralize
            mol = standardize_mol(mol)

            # Export dual InChI + Standard Isomeric SMILES
            smiles, s_inchi, s_key, f_inchi, f_key, stereo = mol_to_representations(mol)

            if smiles is None or f_inchi is None or s_inchi is None:
                raise ValueError("Failed to generate standard representations.")

            std_smiles.append(smiles)
            std_inchi.append(s_inchi)
            std_inchi_key.append(s_key)
            fixed_inchi.append(f_inchi)
            fixed_inchi_key.append(f_key)
            stereo_flag.append(stereo)

        except Exception:
            failed_idx.append(idx)
            std_smiles.append(pd.NA)
            std_inchi.append(pd.NA)
            std_inchi_key.append(pd.NA)
            fixed_inchi.append(pd.NA)
            fixed_inchi_key.append(pd.NA)
            stereo_flag.append(pd.NA)

    df["Standard Isomeric SMILES"] = std_smiles
    df["Standard InChI"] = std_inchi
    df["Standard InChI Key"] = std_inchi_key
    df["Fixed-H InChI"] = fixed_inchi
    df["Fixed-H InChI Key"] = fixed_inchi_key
    df["Stereochemistry Flag"] = stereo_flag

    failed_std_df = df.iloc[failed_idx].copy()
    standardized_df = df.drop(index=failed_idx).reset_index(drop=True)

    return standardized_df, failed_std_df
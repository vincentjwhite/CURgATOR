#!/usr/bin/env python
# coding: utf-8

# Import Tools
import pandas as pd
import rdkit
import numpy as np

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, Crippen, FindMolChiralCenters, QED
from rdkit.Chem.Scaffolds import MurckoScaffold
from tqdm import tqdm

def featurize_rdkit(df):
    feat_fail_idx = []
    feature_rows = []

    smi_list = df["Standard Isomeric SMILES"].tolist()

    for idx, smi in enumerate(tqdm(smi_list, total=len(smi_list), desc="Running RDKit featurization")):
        if not isinstance(smi, str) or not smi.strip():
            feat_fail_idx.append(idx)
            continue

        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            feat_fail_idx.append(idx)
            continue

        try:
            mol_H = Chem.AddHs(mol)

            features = {
                "Molecular Weight": Descriptors.MolWt(mol),
                "AlogP": Crippen.MolLogP(mol),
                "Topological Polar Surface Area": rdMolDescriptors.CalcTPSA(mol),
                "QED Likeness": QED.qed(mol),
                "Molecular Formula": rdMolDescriptors.CalcMolFormula(mol),
                "Total Atom Count": mol_H.GetNumAtoms(),
                "Heavy Atom Count": rdMolDescriptors.CalcNumHeavyAtoms(mol),
                "Formal Charge": Chem.GetFormalCharge(mol),
                "Hydrogen Bond Acceptors": rdMolDescriptors.CalcNumHBA(mol),
                "Hydrogen Bond Donors": rdMolDescriptors.CalcNumHBD(mol),
                "Rotatable Bond Count": rdMolDescriptors.CalcNumRotatableBonds(mol),
                "Aromatic Ring Count": rdMolDescriptors.CalcNumAromaticRings(mol),
                "Fraction sp3 C": rdMolDescriptors.CalcFractionCSP3(mol),
                "Chiral Center Count": len(Chem.FindMolChiralCenters(mol, includeUnassigned=True)),
            }                    

            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            features["Murcko Scaffold"] = Chem.MolToSmiles(scaffold, canonical=True, isomericSmiles=True)
            del mol
            del mol_H
            del scaffold

            # Ro5 violations
            violations = 0
            if features["Molecular Weight"] > 500:
                violations += 1
            if features["AlogP"] > 5:
                violations += 1
            if features["Hydrogen Bond Donors"] > 5:
                violations += 1
            if features["Hydrogen Bond Acceptors"] > 10:
                violations += 1

            features["Ro5 Violations"] = violations

            feature_rows.append((idx, features))

        except Exception:
            feat_fail_idx.append(idx)

    feature_df = pd.DataFrame(
        [f for _, f in feature_rows],
        index=[i for i, _ in feature_rows]
    )
     
    float_cols = [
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
    ]
     
    for col in float_cols:
        if col in feature_df.columns:
            feature_df[col] = feature_df[col].astype("float32")
     
    for col in feature_df.columns:
        df.loc[feature_df.index, col] = feature_df[col]
     
    feat_df = df.copy()

    del df
    
    removed_df = feat_df.iloc[feat_fail_idx].copy()

    feat_df = feat_df.drop(index=feat_fail_idx).reset_index(drop=True)
    removed_df = removed_df.reset_index(drop=True)
    
    return feat_df, removed_df

def filter_extreme_compounds(df, inchi_col="Fixed-H InChI"):

    masks = {}
    masks["MW"] = df["Molecular Weight"] > 2000
    masks["TAC"] = df["Total Atom Count"] > 250
    masks["HAC"] = df["Heavy Atom Count"] > 125
    masks["LogP"] = (df["AlogP"] <= -10) | (df["AlogP"] >= 30)
    masks["TPSA"] = df["Topological Polar Surface Area"] > 700
    masks["RBC"] = df["Rotatable Bond Count"] > 60
    masks["HBA"] = df["Hydrogen Bond Acceptors"] > 40
    masks["HBD"] = df["Hydrogen Bond Donors"] > 30
    masks["ARC"] = df["Aromatic Ring Count"] > 9
    masks["FC"] = (df["Formal Charge"] <= -2) | (df["Formal Charge"] >= 2)
    masks["CCC"] = df["Chiral Center Count"] > 30

    extreme_mask = np.logical_or.reduce(list(masks.values()))
    extreme_df = df[extreme_mask].drop_duplicates(subset=inchi_col).reset_index(drop=True)

    non_extreme_df = df[~df[inchi_col].isin(extreme_df[inchi_col])].reset_index(drop=True)

    return non_extreme_df, extreme_df

def provenance_restore(final_df, dup_df, dedup):
    """
    Addresses duplicates removed during deduplication stages.
    Restores provenance by original InChI (dedup=1) or post-standardization Fixed-H InChI (dedup=2).
    """
    if dedup == 1:
        inchi_col = "InChI"
    elif dedup == 2:
        inchi_col = "Fixed-H InChI"
        
    source_col = "Source"
    
    id_cols = [
        "PubChem ID",
        "COCONUT ID",
        "ChEMBL ID"
    ]

    metadata_cols = [
        "Name",
        "Chemical Class",
        "Chemical Subclass",
        "Chemical Super Class",
        "Direct Parent Classification",
        "NP Pathway",
        "NP Super Class",
        "NP Class",
        "Organism(s)",
        "DOI(s)"
    ]
        
    all_cols = id_cols + metadata_cols
    
    for col in all_cols:
        final_df[col] = final_df[col].fillna("").astype(str)
        dup_df[col] = dup_df[col].fillna("").astype(str)
     
    final_df[source_col] = final_df[source_col].fillna("").astype(str)
    dup_df[source_col] = dup_df[source_col].fillna("").astype(str)
    
    combined_df = pd.concat([final_df, dup_df], ignore_index=True)
    
    merged_data = {}
     
    for inchi_val, group in combined_df.groupby(inchi_col):
        
        merged_entry = {}
        
        for col in all_cols:
            values = []
            for val in group[col]:
                if val != "" and val.lower() != "nan":
                    values.extend([x.strip() for x in val.split("|")])

            values = list(dict.fromkeys([v for v in values if v]))
            merged_entry[col] = " | ".join(values)

        pubchem = merged_entry["PubChem ID"]
        coconut = merged_entry["COCONUT ID"]
        chembl = merged_entry["ChEMBL ID"]
        
        has_pubchem = pubchem != ""
        has_coconut = coconut != ""
        has_chembl = chembl != ""
        
        sources = []
        if has_pubchem:
            sources.append("PubChem")
        if has_coconut:
            sources.append("COCONUT")
        if has_chembl:
            sources.append("ChEMBL")
        
        if len(sources) == 0:
            merged_entry[source_col] = "Unknown"
        elif len(sources) == 1:
            merged_entry[source_col] = sources[0]
        else:
            merged_entry[source_col] = "Multiple"
        
        merged_data[inchi_val] = merged_entry
 
    for col in all_cols + [source_col]:
        final_df[col] = final_df[inchi_col].map(
            lambda x: merged_data[x][col]
        )
     
    return final_df
"""Pre-docking ADMET physicochemical profiling and PAINS/Brenk filter via RDKit."""
from __future__ import annotations

import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    smiles_key="smiles",
    id_key=None,
    compounds=None,
    max_lipinski_violations=1,
    reject_pains=True,
    reject_brenk=False,
    strict_smiles=False,
    strip_salts=True,
)


def _cns_mpo_approx(mw: float, clogp: float, tpsa: float, hbd: float) -> float:
    """Wager et al. (2010) continuous desirability sum scaled to [0, 6] across non-pKa terms."""
    def _ramp(val: float, low: float, high: float) -> float:
        if val <= low:
            return 1.0
        if val >= high:
            return 0.0
        return float((high - val) / (high - low))

    def _tent(val: float, low_in: float, low_opt: float, high_opt: float, high_out: float) -> float:
        if low_opt <= val <= high_opt:
            return 1.0
        if val <= low_in or val >= high_out:
            return 0.0
        if val < low_opt:
            return float((val - low_in) / (low_opt - low_in))
        return float((high_out - val) / (high_out - low_opt))

    s_clogp = _ramp(clogp, 3.0, 5.0)
    s_mw = _ramp(mw, 360.0, 500.0)
    s_tpsa = _tent(tpsa, 20.0, 40.0, 90.0, 120.0)
    s_hbd = 1.0 if hbd <= 0 else (_ramp(hbd, 0.5, 3.5))
    # Rescale 4 non-pKa desirability terms cleanly to 0..6 range
    return round(1.5 * (s_clogp + s_mw + s_tpsa + s_hbd), 4)


def _extract_compounds(adata, params: dict) -> pd.DataFrame:
    comp = params["compounds"]
    skey = params["smiles_key"]
    ikey = params["id_key"]
    if comp is not None:
        if isinstance(comp, pd.DataFrame):
            df = comp.copy()
        elif isinstance(comp, (list, tuple)):
            if not comp:
                raise ValueError("compounds list is empty")
            if isinstance(comp[0], dict):
                df = pd.DataFrame(comp)
            else:
                df = pd.DataFrame({skey: list(comp), "compound_id": [f"Mol_{i}" for i in range(len(comp))]})
        else:
            raise ValueError("compounds must be a DataFrame or list of SMILES/dicts")
    elif skey in adata.obs.columns:
        df = pd.DataFrame({skey: adata.obs[skey].astype(str).to_numpy()})
        if ikey and ikey in adata.obs.columns:
            df["compound_id"] = adata.obs[ikey].astype(str).to_numpy()
        else:
            df["compound_id"] = list(adata.obs_names)
    else:
        raise ValueError(f"SMILES column {skey!r} not found in adata.obs and compounds=None")

    if skey not in df.columns:
        raise ValueError(f"SMILES column {skey!r} not found in compounds DataFrame")
    if df.empty:
        raise ValueError("No compounds provided for ADMET/PAINS filtering")
    if "compound_id" not in df.columns:
        if ikey and ikey in df.columns:
            df["compound_id"] = df[ikey].astype(str)
        else:
            df["compound_id"] = [f"Mol_{i}" for i in range(len(df))]
    return df


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")
    df_in = _extract_compounds(adata, p)

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    lfc = rdMolStandardize.LargestFragmentChooser() if p["strip_salts"] else None

    rows = []
    for cid, raw_smi in zip(df_in["compound_id"].astype(str), df_in[p["smiles_key"]]):
        smi_str = "" if pd.isna(raw_smi) else str(raw_smi).strip()
        mol = Chem.MolFromSmiles(smi_str) if smi_str else None
        if mol is None:
            if p["strict_smiles"]:
                raise ValueError(f"Invalid SMILES for compound {cid!r}: {smi_str!r}")
            rows.append({
                "compound_id": cid,
                "input_smiles": smi_str,
                "canonical_smiles": "",
                "valid_smiles": False,
                "mw": float("nan"),
                "clogp": float("nan"),
                "hbd": 0,
                "hba": 0,
                "tpsa": float("nan"),
                "rot_bonds": 0,
                "fsp3": float("nan"),
                "qed": float("nan"),
                "cns_mpo": float("nan"),
                "lipinski_violations": 99,
                "veber_pass": False,
                "pains_alert": False,
                "pains_desc": "",
                "brenk_alert": False,
                "brenk_desc": "",
                "pass_filter": False,
                "reject_reason": "invalid_smiles",
            })
            continue

        if lfc is not None:
            try:
                mol = lfc.choose(mol)
            except Exception:
                pass
        can_smi = Chem.MolToSmiles(mol, canonical=True)
        mw = float(Descriptors.MolWt(mol))
        clogp = float(Descriptors.MolLogP(mol))
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        tpsa = float(rdMolDescriptors.CalcTPSA(mol))
        rot = int(Lipinski.NumRotatableBonds(mol))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
        qed_val = float(QED.qed(mol))
        lip_viol = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)
        veber_ok = (rot <= 10) and (tpsa <= 140.0)

        pains_matches = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
        brenk_matches = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]
        pains_hit = len(pains_matches) > 0
        brenk_hit = len(brenk_matches) > 0

        reasons = []
        if lip_viol > int(p["max_lipinski_violations"]):
            reasons.append("lipinski")
        if p["reject_pains"] and pains_hit:
            reasons.append("pains")
        if p["reject_brenk"] and brenk_hit:
            reasons.append("brenk")

        rows.append({
            "compound_id": cid,
            "input_smiles": smi_str,
            "canonical_smiles": can_smi,
            "valid_smiles": True,
            "mw": round(mw, 2),
            "clogp": round(clogp, 3),
            "hbd": hbd,
            "hba": hba,
            "tpsa": round(tpsa, 2),
            "rot_bonds": rot,
            "fsp3": round(fsp3, 3),
            "qed": round(qed_val, 4),
            "cns_mpo": _cns_mpo_approx(mw, clogp, tpsa, hbd),
            "lipinski_violations": lip_viol,
            "veber_pass": veber_ok,
            "pains_alert": pains_hit,
            "pains_desc": "; ".join(pains_matches[:3]),
            "brenk_alert": brenk_hit,
            "brenk_desc": "; ".join(brenk_matches[:3]),
            "pass_filter": len(reasons) == 0,
            "reject_reason": "|".join(reasons) if reasons else "pass",
        })

    res_df = pd.DataFrame(rows)
    if len(res_df) == adata.n_obs:
        for col in ("valid_smiles", "mw", "clogp", "qed", "lipinski_violations", "pains_alert", "pass_filter"):
            adata.obs[col] = res_df[col].to_numpy()

    adata.uns["admet_pains"] = {
        "table": res_df,
        "n_total": int(len(res_df)),
        "n_valid": int(res_df["valid_smiles"].sum()),
        "n_pass": int(res_df["pass_filter"].sum()),
        "n_pains": int(res_df["pains_alert"].sum()),
    }

    if project is not None:
        res_df.to_csv(table_path(project, "admet_pains_filter"), index=False)
        save_plot_data(res_df, project, "admet_pains_filter")

    return adata

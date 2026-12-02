"""Run a seeded local AutoDock Vina or smina calculation on prepared PDBQT structures."""
from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from bioflow import provenance
from bioflow.project import table_path


def _parse_poses(text: str) -> pd.DataFrame:
    vina = re.findall(
        r"^REMARK VINA RESULT:\s*([-+\d.eE]+)\s+([-+\d.eE]+)\s+([-+\d.eE]+)",
        text,
        re.M,
    )
    if vina:
        frame = pd.DataFrame(vina, columns=["affinity_kcal_mol", "rmsd_lower", "rmsd_upper"]).astype(float)
    else:
        smina = re.findall(r"^REMARK minimizedAffinity\s+([-+\d.eE]+)", text, re.M)
        if not smina:
            raise ValueError("no Vina/smina pose scores returned")
        frame = pd.DataFrame(
            {"affinity_kcal_mol": [float(x) for x in smina], "rmsd_lower": np.nan, "rmsd_upper": np.nan}
        )
    frame.insert(0, "pose", np.arange(1, len(frame) + 1))
    return frame


def run(
    adata,
    project=None,
    receptor=None,
    ligand=None,
    center=None,
    box=None,
    seed: int = 1,
    engine: str = "vina",
    **params,
):
    if engine not in ("vina", "smina"):
        raise ValueError("engine must be vina or smina")
    if center is None or box is None:
        raise ValueError("specify three finite pocket coordinates and three positive box lengths in angstroms")
    center_arr, box_arr = np.asarray(center, dtype=float), np.asarray(box, dtype=float)
    if (
        center_arr.shape != (3,)
        or box_arr.shape != (3,)
        or not np.isfinite([center_arr, box_arr]).all()
        or (box_arr <= 0).any()
    ):
        raise ValueError("specify three finite pocket coordinates and three positive box lengths in angstroms")
    if any(not p or not Path(p).is_file() or Path(p).suffix.lower() != ".pdbqt" for p in (receptor, ligand)):
        raise ValueError("prepared receptor and ligand PDBQT files required")
    if seed is None or isinstance(seed, bool):
        raise ValueError("supply an integer deterministic seed")
    seed_int = int(seed)

    rec_path, lig_path = Path(receptor), Path(ligand)
    provenance.note_input(rec_path)
    provenance.note_input(lig_path)

    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "poses.pdbqt"
        args = [
            engine,
            "--receptor",
            str(rec_path),
            "--ligand",
            str(lig_path),
            "--seed",
            str(seed_int),
            "--cpu",
            "1",
            "--out",
            str(output),
        ]
        for axis, coordinate, size in zip("xyz", center_arr, box_arr, strict=True):
            args += ["--center_" + axis, str(float(coordinate)), "--size_" + axis, str(float(size))]
        subprocess.run(args, check=True, capture_output=True, text=True, timeout=900)
        pose_text = output.read_text(encoding="utf-8")
        frame = _parse_poses(pose_text)
        if project is not None:
            csv_dest = table_path(project, "docking_poses")
            pdbqt_dest = csv_dest.with_suffix(".pdbqt")
            shutil.copy2(output, pdbqt_dest)
            provenance.record_output(project, pdbqt_dest)
            frame.to_csv(csv_dest, index=False)
    adata.uns["docking_poses"] = frame
    return adata

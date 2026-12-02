from __future__ import annotations

import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from bioflow import methods
from bioflow.project import init_project


def test_pocket_validation_and_pose_parser(tmp_path, monkeypatch):
    a = SimpleNamespace(uns={})
    with pytest.raises(ValueError, match="pocket"):
        methods.run("vina_structure_docking", a, center=[1, 2], box=[1, -1, 2])
    p = tmp_path / "mock.pdbqt"
    p.write_text("ATOM\n", encoding="utf-8")
    proj = init_project("dock", tmp_path)

    def mocked_vina(args, **kw):
        assert args[0] == "vina" and args[args.index("--seed") + 1] == "0"
        Path(args[args.index("--out") + 1]).write_text("REMARK VINA RESULT: -7.2 0.0 0.0\n", encoding="utf-8")

    monkeypatch.setattr(subprocess, "run", mocked_vina)
    methods.run(
        "vina_structure_docking",
        a,
        proj,
        receptor=p,
        ligand=p,
        center=[1, 2, 3],
        box=[8, 8, 8],
        seed=0,
    )
    assert a.uns["docking_poses"]["affinity_kcal_mol"].tolist() == [-7.2]
    assert (proj / "results/tables/docking_poses.pdbqt").is_file()

    # smina output format
    def mocked_smina(args, **kw):
        assert args[0] == "smina"
        Path(args[args.index("--out") + 1]).write_text("REMARK minimizedAffinity -8.45\n", encoding="utf-8")

    monkeypatch.setattr(subprocess, "run", mocked_smina)
    methods.run(
        "vina_structure_docking",
        a,
        receptor=p,
        ligand=p,
        center=[1, 2, 3],
        box=[10, 10, 10],
        seed=42,
        engine="smina",
    )
    assert a.uns["docking_poses"]["affinity_kcal_mol"].tolist() == [-8.45]

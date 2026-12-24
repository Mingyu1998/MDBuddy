"""`mdbuddy analyse` on synthetic trajectories (mdtraj itself is not needed)."""

import json
import math

import numpy as np
import pytest
import yaml

from mdbuddy import analyse, cli

N = 10  # lipids per leaflet and side
L = np.array([10.0, 10.0, 10.0])


@pytest.fixture
def build(tmp_path):
    """An already 'built' system: 100 + 100 one-bead lipids and a 20-bead helix through the membrane."""
    gmx = tmp_path / "b" / "gromacs"
    gmx.mkdir(parents=True)
    helix = [[5 + 0.23 * math.cos(1.7 * i), 5 + 0.23 * math.sin(1.7 * i), 3.6 + 0.15 * i] for i in range(20)]
    lip = [[0.5 + i, 0.5 + j, z] for z in (7.0, 3.0) for i in range(N) for j in range(N)]
    xyz = np.array(helix + lip)
    atoms = "".join(f"{i} P2 {i} ALA BB {i} 0\n" for i in range(1, 21))
    (gmx / "topol.top").write_text(f"[ moleculetype ]\nPROT 1\n[ atoms ]\n{atoms}[ moleculetype ]\nPOPC 1\n[ atoms ]\n"
                                   "1 Q5 1 POPC PO4 1 0\n[ system ]\nx\n[ molecules ]\nPROT 1\nPOPC 200\n")
    names = ["BB"] * 20 + ["PO4"] * 200
    with open(gmx / "step5_input.gro", "w") as fh:
        fh.write(f"x\n{len(xyz)}\n" + "".join("%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n" % (i, "X", n, i, *p)
                                              for i, (n, p) in enumerate(zip(names, xyz), 1)) + "10.0 10.0 10.0\n")
    (tmp_path / "b" / "spec.resolved.yaml").write_text(yaml.safe_dump({"name": "b", "protein": {"id": "1bl8"}}))
    (tmp_path / "b" / ".mdbuddy_state.json").write_text(json.dumps({"protein_molecules": [["PROT", 1]]}))
    (gmx / "step6.7_equilibration.xtc").write_text("x")
    (gmx / "step7_production.xtc").write_text("x")
    return tmp_path / "b", xyz


def play(monkeypatch, frame, n=40):
    """Make the trajectory frame(i / n) -> (xyz, box), wrapped into the box like GROMACS writes it."""
    def frames(traj, atoms):
        out = [frame(i / (n - 1)) for i in range(n)]
        return np.arange(n) * 1000.0, [x[atoms] % b for x, b in out], np.array([b for _, b in out])
    monkeypatch.setattr(analyse, "_frames", frames)


def test_a_stable_run(build, monkeypatch):
    path, xyz = build
    shift = np.array([4.0, 3.0, 4.0])  # diffusion across the periodic boundary is not a problem
    play(monkeypatch, lambda s: (xyz + s * shift, L))
    r = analyse.analyse(path)
    assert r["trajectory"] == "step7_production.xtc" and r["warnings"] == []
    assert r["thickness_nm"]["mean"] == pytest.approx(4.0, abs=0.01) and r["lipids_per_leaflet"] == [100, 100]
    assert 0.9 < r["area_per_lipid_nm2"]["mean"] <= 1.0
    assert r["protein"] == {"tilt_deg": 0.0, "depth_change_nm": pytest.approx(0, abs=0.01),
                            "backbone_rmsd_nm": pytest.approx(0, abs=0.002)}
    assert "no sign of a problem" in analyse.report(r)


def test_area_drift(build, monkeypatch):
    path, xyz = build
    play(monkeypatch, lambda s: (xyz * [1 - 0.1 * s, 1 - 0.1 * s, 1], L * [1 - 0.1 * s, 1 - 0.1 * s, 1]))
    w = " ".join(analyse.analyse(path)["warnings"])
    assert "still changes" in w and "shrank" in w and "pair_list" in w


def test_protein_tilt_and_depth(build, monkeypatch):
    path, xyz = build
    a = math.radians(40)
    R = np.array([[1, 0, 0], [0, math.cos(a), -math.sin(a)], [0, math.sin(a), math.cos(a)]])

    def frame(s):
        x = xyz.copy()
        if s > 0.3:
            c = x[:20].mean(axis=0)
            x[:20] = (x[:20] - c) @ R.T + c + [0, 0, 1.5]
        return x, L
    play(monkeypatch, frame)
    r = analyse.analyse(path)
    assert r["protein"]["tilt_deg"] == pytest.approx(40, abs=0.5)
    assert r["protein"]["depth_change_nm"] == pytest.approx(1.5, abs=0.01)
    assert len(r["warnings"]) == 2


def test_stacked_membranes_only_report_the_box(build, monkeypatch):
    path, xyz = build
    (path / "spec.resolved.yaml").write_text(yaml.safe_dump({
        "name": "b", "protein": {"source": "none"}, "membrane": {"box": [10, 10, 10]},
        "coby": {"membranes": ["lipid:POPC:1 cz:-3", "lipid:POPC:1 cz:3"]}}))
    play(monkeypatch, lambda s: (xyz, L))
    r = analyse.analyse(path)
    assert "several membranes" in r["note"] and "thickness_nm" not in r


def test_command_line(build, monkeypatch, capsys, tmp_path):
    path, xyz = build
    play(monkeypatch, lambda s: (xyz, L))
    assert cli.main(["analyse", str(path), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["frames"] == 40
    assert cli.main(["analyse", str(tmp_path / "nothing")]) == 1
    for f in (path / "gromacs").glob("*.xtc"):
        f.unlink()
    assert cli.main(["analyse", str(path)]) == 1 and "run the simulation first" in capsys.readouterr().err

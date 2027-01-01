"""The all-atom health check: what it measures, and what it warns about.

The trajectory readers (mdtraj) and the topology reader (ParmEd) are not used here: the frames and the atom
table are made by hand, so that the measurements themselves are tested.
"""

import json
import math
import os
import types

import numpy as np
import pytest

from mdbuddy.analyse import AnalysisError
from mdbuddy.atomistic import analyse
from test_atomistic import make

BOX = np.array([4.0, 4.0, 8.0])


def system(protein=(), ligands=None, lipid_heads=(), hydrogens=(), resname=None, copies=None):
    """A stand-in for analyse.System: only what the measurements read."""
    s = types.SimpleNamespace(
        backbone=np.array(protein, int), protein=np.array(protein, int),
        ligands={k: np.array(v, int) for k, v in (ligands or {}).items()},
        lipid_heads=np.array(lipid_heads, int), hydrogens=np.array(hydrogens, int) if len(hydrogens) else [],
        resname=resname or {}, copies=copies or {}, n_atoms=0)
    s.label = lambda r: analyse.System.label(s, r)
    return s


def frames(xyz_list, box=BOX, volume=None, angles=(90, 90, 90)):
    cell = analyse.cell_matrix(box, angles)
    return [(float(i), np.asarray(x, float), cell, float(volume or abs(np.linalg.det(cell))))
            for i, x in enumerate(xyz_list)]


# --- reading ----------------------------------------------------------------------------------

def test_the_nearest_image_follows_the_cell_vectors():
    """In a truncated octahedron an atom can be one cell vector away, which the box lengths alone do not describe."""
    cell = analyse.cell_matrix([4.0, 4.0, 4.0], [109.4712] * 3)
    d = np.array([[0.1, 0.05, 0.0]])
    assert analyse.nearest(d + cell[2], cell) == pytest.approx(d, abs=1e-6)
    assert analyse.nearest(d + cell[0] - cell[1], cell) == pytest.approx(d, abs=1e-6)
    cube = analyse.cell_matrix([4.0, 4.0, 8.0], [90, 90, 90])
    assert analyse.nearest(np.array([[3.9, -3.5, 7.0]]), cube) == pytest.approx(np.array([[-0.1, 0.5, -1.0]]), abs=1e-6)
    # a group is moved by a whole cell vector, never onto the anchor
    group = np.array([[3.9, 0.1, 0.1], [3.8, 0.1, 0.1]])
    moved = analyse.to_nearest(group, np.array([0.1, 0.1, 0.1]), cube)
    assert moved == pytest.approx(group - [4.0, 0, 0]) and np.allclose(moved[0] - moved[1], group[0] - group[1])


def test_volume_of_a_cube_and_of_a_truncated_octahedron():
    assert analyse._volume([3.0, 3.0, 3.0], [90, 90, 90]) == pytest.approx(27.0)
    # GROMACS' octahedron: the cell holds about 77 % of the cube around it
    assert analyse._volume([3.0, 3.0, 3.0], [109.4712, 109.4712, 109.4712]) == pytest.approx(27 * 0.7698, rel=1e-3)
    assert analyse._volume([3.0, 3.0, 3.0], [70.5288, 109.4712, 70.5288]) == pytest.approx(27 * 0.7698, rel=1e-3)


def test_gro_is_read_with_three_and_with_six_decimals(tmp_path):
    for width, text in ((8, f"{1.5:8.3f}{2.5:8.3f}{3.5:8.3f}"), (11, f"{1.5:11.6f}{2.5:11.6f}{3.5:11.6f}")):
        p = tmp_path / f"w{width}.gro"
        p.write_text(f"x\n1\n{1:>5}ALA  {'CA':>5}{1:5d}{text}\n   4 4 8\n")
        assert analyse.read_gro_xyz(p).tolist() == [[1.5, 2.5, 3.5]]


def test_trajectories_are_listed_in_the_order_of_the_protocol(tmp_path):
    for engine, names in (("gromacs", ("step1_minimization.xtc", "step2.1_equilibration.xtc", "step3_production.xtc")),
                          ("amber", ("step3_production_001.nc",)), ("openmm", ("step2.1_equilibration.dcd",))):
        (tmp_path / engine).mkdir()
        for n in names:
            (tmp_path / engine / n).write_text("x")
    (tmp_path / "gromacs" / "empty.xtc").touch()
    found = [p.name for p in analyse.trajectories(tmp_path)]
    assert found == ["step2.1_equilibration.xtc", "step3_production.xtc", "step3_production_001.nc",
                     "step2.1_equilibration.dcd"]
    assert analyse._engine(tmp_path / "amber" / "step3_production_001.nc") == ("amber", 0.1)
    with pytest.raises(AnalysisError, match="not a trajectory"):
        analyse._engine(tmp_path / "x.trr")


# --- the protein ------------------------------------------------------------------------------

def test_a_protein_that_only_moves_through_the_box_has_no_rmsd():
    start = np.array([[1.0, 1.0, 1.0], [1.3, 1.0, 1.0], [1.3, 1.3, 1.0], [1.0, 1.3, 1.3]])
    shifted = (start + [3.9, 0.0, 0.0]) % BOX  # wrapped: two atoms are now at the other face
    every = analyse._measure(system(protein=range(4)), frames([start, shifted]), start, membrane=False)
    assert every["backbone_rmsd_nm"] == pytest.approx([0.0, 0.0], abs=1e-6)
    assert float(np.max(every["rmsf_nm"])) == pytest.approx(0.0, abs=1e-6)
    warnings = []
    r = analyse._protein(every, 1, warnings, system(protein=range(4)))
    assert r["protein"]["backbone_rmsd_nm"] == 0.0 and not warnings


def test_a_protein_that_falls_apart_is_reported():
    start = np.array([[1.0, 1.0, 1.0], [1.3, 1.0, 1.0], [1.6, 1.0, 1.0], [1.9, 1.0, 1.0]])
    moved = start + [[0, 0, 0], [0, 0.9, 0], [0, -0.9, 0], [0, 0, 1.1]]
    every = analyse._measure(system(protein=range(4)), frames([start, moved, moved]), start, membrane=False)
    warnings = []
    r = analyse._protein(every, 1, warnings, system(protein=range(4)))
    assert r["protein"]["backbone_rmsd_nm"] > analyse.RMSD_NM and r["protein"]["rmsf_nm"]["max"] > 0.1
    assert "backbone RMSD to the start" in warnings[0]


# --- ligands ----------------------------------------------------------------------------------

def make_ligand_system(copies=1):
    protein = list(range(6))
    ligands = {1: [6, 7]} if copies == 1 else {1: [6, 7], 2: [8, 9]}
    return system(protein=protein, ligands=ligands, resname={1: "BNZ", 2: "BNZ"}, copies={"BNZ": copies})


def test_a_ligand_that_sits_still_has_not_moved_even_across_the_boundary():
    start = np.vstack([np.array([[0.2, 0.2, 0.2], [0.5, 0.2, 0.2], [0.5, 0.5, 0.2], [0.2, 0.5, 0.5],
                                 [0.2, 0.2, 0.5], [0.5, 0.5, 0.5]]), [[0.35, 0.35, 0.1], [0.35, 0.35, 0.05]]])
    wrapped = start % BOX  # the ligand is at the z face: its image is at the other side
    wrapped[6:, 2] = (wrapped[6:, 2] - 0.2) % BOX[2]
    every = analyse._measure(make_ligand_system(), frames([start, wrapped]), start, membrane=False)
    assert every["ligand_rmsd_nm"]["BNZ"][1] < 0.25  # the 0.2 nm shift, not a box length
    assert max(every["ligand_contact_nm"]["BNZ"]) < 0.6
    warnings = []
    r = analyse._ligands(every, 1, warnings, make_ligand_system())
    assert r["ligands"]["BNZ"]["frames_in_contact"] == 1.0 and not warnings


def test_a_ligand_that_leaves_is_reported_and_copies_are_told_apart():
    start = np.vstack([np.zeros((6, 3)) + [[0.5, 0.5, 0.5], [0.8, 0.5, 0.5], [0.8, 0.8, 0.5],
                                           [0.5, 0.8, 0.8], [0.5, 0.5, 0.8], [0.8, 0.8, 0.8]],
                       [[0.65, 0.65, 0.3], [0.65, 0.65, 0.25]], [[0.65, 0.3, 0.65], [0.65, 0.25, 0.65]]])
    gone = start.copy()
    gone[6:8] += [0.0, 0.0, -1.5]  # the first copy swims away
    every = analyse._measure(make_ligand_system(2), frames([start, gone, gone]), start, membrane=False)
    warnings = []
    r = analyse._ligands(every, 1, warnings, make_ligand_system(2))
    assert set(r["ligands"]) == {"BNZ_1", "BNZ_2"}
    assert r["ligands"]["BNZ_1"]["moved_nm"] > analyse.LIGAND_NM and r["ligands"]["BNZ_2"]["moved_nm"] < 0.01
    assert any("BNZ_1 moved" in w for w in warnings) and not any("BNZ_2 moved" in w for w in warnings)
    assert any("only" in w and "BNZ_1" in w for w in warnings)


# --- the membrane -----------------------------------------------------------------------------

def bilayer(thickness=3.8, n=8, z0=4.0):
    """Head groups in two leaflets around z0, and a CH2 group in each chain pointing along z."""
    heads, hydrogens, xyz = [], [], []
    for side in (+1, -1):
        for i in range(n):
            heads.append(len(xyz))
            xyz.append([0.5 + (i % 4), 0.5 + (i // 4), z0 + side * thickness / 2])
            xyz += [[0.5 + (i % 4), 0.5 + (i // 4), z0 + side * (thickness / 2 - 0.5)],
                    [0.5 + (i % 4), 0.5 + (i // 4), z0 + side * (thickness / 2 - 0.6)]]
            hydrogens.append((len(xyz) - 2, len(xyz) - 1))
    return np.array(xyz), heads, hydrogens


def test_membrane_thickness_area_and_chain_order():
    xyz, heads, hydrogens = bilayer(thickness=3.8, n=8)
    box = np.array([4.0, 2.0, 8.0])
    s = system(lipid_heads=heads, hydrogens=hydrogens)
    every = analyse._measure(s, frames([xyz, xyz], box=box), xyz, membrane=True)
    assert every["thickness_nm"] == pytest.approx([3.8, 3.8])
    assert every["area_per_lipid_nm2"] == pytest.approx([1.0, 1.0])  # 4 x 2 nm2 for 8 lipids per leaflet
    assert every["order_parameter"] == pytest.approx([1.0, 1.0])  # C-H along z: |SCD| is 1
    r = analyse._membrane(every, 1, [], s)
    assert r["membrane"]["lipids"] == 16 and r["membrane"]["thickness_nm"]["mean"] == 3.8
    assert r["membrane"]["chain_order"] == 1.0 and "fluid bilayer" in r["membrane"]["chain_order_note"]


def test_a_bilayer_across_the_periodic_boundary_is_still_one_bilayer():
    """The leaflets are found around the middle of the head groups, wherever the box puts them."""
    xyz, heads, hydrogens = bilayer(thickness=3.0, n=4, z0=0.2)
    box = np.array([4.0, 4.0, 8.0])
    every = analyse._measure(system(lipid_heads=heads, hydrogens=hydrogens), frames([xyz % box], box=box), xyz % box,
                             membrane=True)
    assert every["thickness_nm"][0] == pytest.approx(3.0, abs=1e-6)


def test_the_area_per_lipid_leaves_out_the_protein(tmp_path):
    xyz, heads, hydrogens = bilayer(thickness=3.8, n=8)
    box = np.array([4.0, 4.0, 8.0])
    square = np.array([[1.0, 1.0, 4.0], [2.0, 1.0, 4.0], [2.0, 2.0, 4.0], [1.0, 2.0, 4.0]])  # 1 nm2 in the membrane
    full = np.vstack([square, xyz])
    s = system(protein=range(4), lipid_heads=[i + 4 for i in heads], hydrogens=[(a + 4, b + 4) for a, b in hydrogens])
    every = analyse._measure(s, frames([full], box=box), full, membrane=True)
    assert every["area_per_lipid_nm2"][0] == pytest.approx((16 - 1) / 8)
    assert every["thickness_near_nm"][0] is None or every["thickness_near_nm"][0] == pytest.approx(3.8)


def test_an_unequilibrated_membrane_is_reported():
    s = system(lipid_heads=[0, 1])
    every = {"area_per_lipid_nm2": [0.60, 0.62, 0.64, 0.68], "thickness_nm": [4.0] * 4, "thickness_near_nm": [None] * 4,
             "order_parameter": []}
    warnings = []
    analyse._membrane(every, 1, warnings, s)
    assert "area per lipid still changes" in warnings[0]


# --- the whole report -------------------------------------------------------------------------

def test_report_reads_as_a_health_check():
    r = {"engine": "amber", "trajectory": "step3_production.nc", "frames": 50, "atoms": 1000,
         "box_nm": {"first": [4, 4, 8], "last": [3.9, 3.9, 7.9]}, "volume_drift": -0.004,
         "volume_nm3": {"mean": 120.0, "last": 120.0}, "density_g_cm3": {"mean": 1.01, "last": 1.01},
         "time_ns": [0, 100], "protein": {"backbone_rmsd_nm": 0.21, "rmsf_nm": {"mean": 0.09, "max": 0.3}},
         "ligands": {"BNZ": {"moved_nm": 0.12, "closest_to_solute_nm": 0.18, "frames_in_contact": 1.0}},
         "membrane": {"lipids": 160, "area_per_lipid_nm2": {"mean": 0.64, "last": 0.64},
                      "thickness_nm": {"mean": 3.9, "last": 3.9}, "thickness_near_protein_nm": 3.6,
                      "chain_order": 0.21, "chain_order_note": "x"}, "warnings": []}
    text = analyse.report(r)
    assert "step3_production.nc (amber): 50 frames" in text and "0 to 100 ns" in text
    assert "density        1.010 g/cm3" in text and "backbone RMSD 0.210 nm" in text
    assert "BNZ            moved 0.12 nm" in text and "in contact in 100% of frames" in text
    assert "area per lipid 0.640 nm2 (160 lipids" in text and "3.60 nm near the protein" in text
    assert "no sign of a problem" in text
    assert "WARNING x" in analyse.report({**r, "warnings": ["x"]})


def test_a_martini_build_is_sent_to_the_other_command(tmp_path):
    (tmp_path / "spec.resolved.yaml").write_text("mdbuddy: 1\n")
    (tmp_path / "mdbuddy.lock.json").write_text(json.dumps({"kind": "martini"}))
    with pytest.raises(AnalysisError, match="use `mdbuddy analyse`"):
        analyse.analyse(tmp_path)

def test_what_a_library_prints_while_reading_stays_out_of_the_json(capfd):
    """mdtraj announces every DCD file it opens, straight to file descriptor 1, and `--json` would then not be
    able to read its own output back."""
    print("before")
    with analyse.quiet():
        os.write(1, b"dcdplugin) detected standard 32-bit DCD file\n")
        try:    # the same through C's own buffered stdout, which is how mdtraj writes it
            import ctypes

            ctypes.CDLL(None).printf(b"dcdplugin) CHARMM format DCD file\n")
        except Exception:   # pragma: no cover - no libc to call
            pass
    print("after")
    out, err = capfd.readouterr()
    assert "dcdplugin" in err and "dcdplugin" not in out
    assert "CHARMM format" in err and "CHARMM format" not in out
    assert "before" in out and "after" in out

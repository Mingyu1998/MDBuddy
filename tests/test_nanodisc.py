"""Nanodiscs: belt geometry (checked against PDB 2N5E), the build, and the checks that guard it."""

import json
import math

import numpy as np
import pytest

from mdbuddy import analyse, nanodisc, pipeline, spec, topology
from mdbuddy.structure import read_pdb, write_pdb

quiet = {"log": lambda m: None}
SEQ_2N5E = ("STFSKLREQLGPVTQEFWDNLEKETEGLRQEMSKDLEEVKAKVQPYLDDFQKKWQEEMELYRQKVEPLGEEMRDRARAHVDALRTHLAPYSDELRQRLAARLEALKENG"
            "GARLAEYHAKATEHLSTLSEKAKPALEDLRQGLLPVLESFKVSFLSALEEYTKKLNTQ")  # SEQRES, MSP1D1dH5


def belts(name="MSP1D1dH5"):
    s = nanodisc.SCAFFOLDS[name]
    atoms = nanodisc.build_belts(s.sequence, s.centre)
    return s, atoms, {(a.chain, a.resid, a.name): np.array([a.x, a.y, a.z]) for a in atoms}


# --- the belts ------------------------------------------------------------------------------

def test_scaffold_sequences():
    s = {k: v.sequence for k, v in nanodisc.SCAFFOLDS.items()}
    assert len(nanodisc.APOA1) == 243
    assert s["MSP1D1dH5"] == SEQ_2N5E[11:]
    assert s["MSP1D1"][:4] == "PVTQ" and len(s["MSP1D1"]) == 178
    h5 = "PLRAELQEGARQKLHELQEKLS"
    assert s["MSP1D1"].count(h5) == 1 and s["MSP1D1"].replace(h5, "") == s["MSP1D1dH5"]
    assert s["MSP1E3D1"].count(h5) == 2 and len(s["MSP1E3D1"]) == 178 + 66  # helices 4-6 twice


@pytest.mark.parametrize("name, nm", [("MSP1D1dH4H5", 7.1), ("MSP1D1dH5", 8.4), ("MSP1D1", 9.5), ("MSP1E3D1", 12.6)])
def test_disc_size_follows_experiment(name, nm):
    """Diameters: Hagn et al. 2013 (Table 1) and, for MSP1E3D1, about 12-13 nm."""
    radius = nanodisc.ring_radius(len(nanodisc.SCAFFOLDS[name].sequence))
    assert 2 * (radius + nanodisc.HELIX_RADIUS) / 10 == pytest.approx(nm, abs=0.5)


def test_belt_geometry_matches_the_nmr_structure():
    s, atoms, at = belts()
    n = len(s.sequence)
    xyz = {c: np.array([at[c, i, "CA"] for i in range(1, n + 1)]) for c in "AB"}
    assert np.hypot(*xyz["A"][:, :2].T).mean() == pytest.approx(36.7, abs=1.5)  # 2N5E: 36.7 A
    assert xyz["A"][:, 2].mean() - xyz["B"][:, 2].mean() == pytest.approx(11.8, abs=0.5)  # 2N5E: 11.8 A
    angle = {c: np.unwrap(np.arctan2(xyz[c][:, 1], xyz[c][:, 0])) for c in "AB"}
    assert angle["A"][-1] < angle["A"][0] and angle["B"][-1] > angle["B"][0]  # upper clockwise, antiparallel
    # residues i and j face each other when i + j is constant; 2N5E: 129 with its 11 extra residues
    i = 30
    j = int(np.argmin(np.abs(np.angle(np.exp(1j * (angle["B"] - angle["A"][i]))))))
    assert abs((i + 11) + (j + 11) - 129) <= 3


def test_belts_are_proper_helices():
    s, atoms, at = belts("MSP1D1")
    n = len(s.sequence)
    bond = [np.linalg.norm(at["A", i, "C"] - at["A", i + 1, "N"]) for i in range(1, n)]
    assert 1.28 < min(bond) and max(bond) < 1.38
    assert np.linalg.norm(at["A", n, "C"] - at["A", 1, "N"]) > 4  # the ends do not touch
    for i in range(1, n + 1):
        if ("A", i, "CB") in at:  # L-amino acids
            ca = at["A", i, "CA"]
            assert np.dot(np.cross(at["A", i, "N"] - ca, at["A", i, "C"] - ca), at["A", i, "CB"] - ca) > 0
    inwards = {aa: np.mean([np.hypot(*at["A", i, "CA"][:2]) - np.hypot(*at["A", i, "CB"][:2])
                            for i in range(1, n + 1) if s.sequence[i - 1] in aa]) for aa in ("LVFWM", "DEKR")}
    assert inwards["LVFWM"] > 0.3 > 0 > inwards["DEKR"]  # hydrophobic face to the lipids


@pytest.mark.parametrize("name", list(nanodisc.SCAFFOLDS))
def test_belts_do_not_overlap(name):
    """martinize2 bonds atoms by distance, so overlapping belts would become one molecule."""
    from mdbuddy.prepare import find_incomplete
    _, atoms, _ = belts(name)
    assert find_incomplete(atoms) == []
    a, b = (np.array([[t.x, t.y, t.z] for t in atoms if t.chain == c]) for c in "AB")
    assert min(np.linalg.norm(b - p, axis=1).min() for p in a) > 2.5


def test_belt_from_a_structure(tmp_path):
    _, atoms, _ = belts()
    a = math.radians(50)
    R = np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])
    for t in atoms:
        t.x, t.y, t.z = R @ [t.x, t.y, t.z] + [30, -20, 10]
    write_pdb(tmp_path / "belt.pdb", atoms)
    ca = np.array([[t.x, t.y, t.z] for t in nanodisc.read_belts(tmp_path / "belt.pdb") if t.name == "CA"])
    assert np.abs(ca.mean(axis=0)).max() < 0.5 and np.abs(ca[:, 2]).max() < 9
    write_pdb(tmp_path / "half.pdb", [t for t in atoms if t.resid < 80 and t.chain == "A"])
    with pytest.raises(nanodisc.NanodiscError, match="not a closed belt"):
        nanodisc.read_belts(tmp_path / "half.pdb")


# --- spec -----------------------------------------------------------------------------------

def mkspec(protein=None, nd=None, **kw):
    return spec.from_dict({"name": "disc", "protein": protein or {"source": "none"}, "nanodisc": nd or {},
                           "membrane": {"type": "nanodisc", **kw.pop("membrane", {})}, **kw})


@pytest.mark.parametrize("kw, expect", [
    ({"nd": {"belt": "MSP9"}}, "must be one of MSP1D1dH4H5"),
    ({"nd": {"sequence": "LLKB" * 40}}, "unknown letters: B"),
    ({"nd": {"sequence": "LLK"}}, "it has 3"),
    ({"nd": {"sequence": "LLKE" * 40, "structure": "b.pdb"}}, "either sequence or structure"),
    ({"nd": {"lipids_per_leaflet": 1}}, "lipids_per_leaflet"),
    ({"coby": {"membranes": ["lipid:POPC:1"]}}, "remove coby.membranes"),
    ({"protein": {"id": "1bl8", "orientation": "self_assembly"}}, "self_assembly"),
    ({"membrane": {"type": "vesicle"}}, "membrane.type"),
])
def test_spec_problems(kw, expect):
    with pytest.raises(spec.SpecError, match=expect):
        mkspec(**kw)


def test_disc_defaults():
    s = mkspec()
    assert s.sim["comm_groups"] == ["System"] and s.sim["coupling_groups"] == ["Protein", "MEMBRANE", "SOLVENT"]
    assert s.needs_martinize and not s.has_atomistic_protein


def test_lipid_counts():
    assert nanodisc.lipid_counts({"POPC": 3, "POPG": 1}, 50) == {"POPC": 38, "POPG": 12}
    assert sum(nanodisc.lipid_counts({"A": 1, "B": 1, "C": 1}, 50).values()) == 50


# --- the build ------------------------------------------------------------------------------

def test_empty_disc(tmp_path, fake_tools):
    s = mkspec(nd={"lipids_per_leaflet": 80})
    s.source_path = tmp_path / "disc.yaml"
    logs = []
    out = pipeline.build(s, log=logs.append)["output_dir"]
    kw = json.loads((out / "03_membrane" / "coby_kwargs.json").read_text())
    assert "membrane_border:True" in kw["protein"] and "moleculetypes:BELT_0:2" in kw["protein"]
    assert "inside_protein:True patch:circle:" in kw["membrane"] and "lipid:POPC:80" in kw["membrane"]
    assert "lipid_optim:abs_val" in kw["membrane"]
    assert len(set(kw["box"])) == 1 and kw["box"][0] >= 13  # a cube, so that the disc can turn round
    args = (out / "02_cg" / "belt" / "args.txt").read_text()
    assert "-merge A -merge B" in args and f"-ss {'H' * 356}" in args
    assert topology.parse(out / "gromacs" / "topol.top").molecules[0] == ("BELT_0", 2)
    for stage in ("step6.2_equilibration", "step7_production"):
        mdp = (out / "gromacs" / f"{stage}.mdp").read_text()
        assert "= isotropic" in mdp and "semiisotropic" not in mdp
    assert any("all inside the belt" in l for l in logs) and any("80 DMPC per leaflet" in l for l in logs)
    pipeline.build(s, from_stage="membrane", **quiet)  # the ring is remembered


def test_disc_with_a_protein(tmp_path, opm_pdb, fake_tools):
    s = mkspec(protein={"source": "file", "path": str(opm_pdb), "orientation": "opm"}, coarse_grain={"dssp": "none"})
    s.source_path = tmp_path / "disc.yaml"
    out = pipeline.build(s, **quiet)["output_dir"]
    protein, belt = json.loads((out / "03_membrane" / "coby_kwargs.json").read_text())["protein"]
    assert " cx:" in protein and "membrane_border" not in protein and "membrane_border:True" in belt
    assert topology.parse(out / "gromacs" / "topol.top").molecules[:2] == [("protein_0", 1), ("BELT_0", 2)]


def test_lipids_outside_the_belt_are_an_error(tmp_path):
    """Such a disc has a valid topology and passes grompp, so only this check can catch it."""
    top = tmp_path / "t.top"
    top.write_text("[ moleculetype ]\nPOPC 1\n[ atoms ]\n1 Q1 1 POPC NC3 1 1\n2 Q5 1 POPC PO4 2 -1\n[ molecules ]\nPOPC 4\n")
    info = topology.parse(top)
    ring = {"name": "MSP1D1", "radius_nm": 4.3}

    def gro(points):
        beads = [(n, p) for p in points for n in ("NC3", "PO4")]
        (tmp_path / "s.gro").write_text(f"x\n{len(beads)}\n" + "".join(
            "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n" % (1, "POPC", n, 1, *p) for n, p in beads) + "15.0 15.0 15.0\n")
        return nanodisc.check_disc(tmp_path / "s.gro", info.molecules, info, ["POPC"], ring)
    good = gro([(7.5, 7.5, 9.5), (9, 7.5, 9.5), (7.5, 7.5, 5.5), (6, 7.5, 5.5)])
    assert (good["lipids_upper"], good["lipids_lower"]) == (2, 2)
    with pytest.raises(nanodisc.NanodiscError, match="1 of 4 lipids are outside"):
        gro([(7.5, 7.5, 9.5), (13, 7.5, 9.5), (7.5, 7.5, 5.5), (6, 7.5, 5.5)])
    with pytest.raises(nanodisc.NanodiscError, match="0 in the lower"):
        gro([(7.5, 7.5, 9.5)] * 4)


def test_protein_must_fit(opm_pdb):
    atoms = [a for a in read_pdb(opm_pdb)[0] if a.name == "CA"]
    for k, a in enumerate(atoms):  # a wide protein: a circle of 3 nm radius
        t = 2 * math.pi * k / len(atoms)
        a.x, a.y, a.z = 30 * math.cos(t), 30 * math.sin(t), 0.0
    small, right = ({"name": n, "radius_nm": nanodisc.ring_radius(len(nanodisc.SCAFFOLDS[n].sequence)) / 10}
                    for n in ("MSP1D1dH5", "MSP1D1"))
    with pytest.raises(nanodisc.NanodiscError, match="does not fit.*use nanodisc.belt: MSP1D1$"):
        nanodisc.check_fit({**small, "radius_nm": 3.6}, atoms, 0.0)
    assert nanodisc.check_fit(right, atoms, 0.0) is None
    tight = nanodisc.check_fit(small, atoms, 0.0)
    assert "less than one shell of lipids: use nanodisc.belt: MSP1D1" in tight


# --- afterwards -----------------------------------------------------------------------------

def test_analyse_follows_a_tumbling_disc(tmp_path, monkeypatch):
    gmx = tmp_path / "gromacs"
    gmx.mkdir()
    ring = [(4 * math.cos(t), 4 * math.sin(t), z) for z in (0.6, -0.6) for t in np.linspace(0, 2 * math.pi, 40, False)]
    prot = [(0.2 * math.cos(1.7 * i), 0.2 * math.sin(1.7 * i), -1.5 + 0.15 * i) for i in range(20)]
    lip = [(r * math.cos(t), r * math.sin(t), z) for z in (2, -2) for r in (1, 2, 3) for t in np.linspace(0, 6, 8, False)]
    xyz = np.array(prot + ring + lip)
    bb = lambda n: "".join(f"{i} P2 {i} ALA BB {i} 0\n" for i in range(1, n + 1))
    (gmx / "topol.top").write_text(f"[ moleculetype ]\nPROT 1\n[ atoms ]\n{bb(20)}[ moleculetype ]\nBELT_0 1\n[ atoms ]\n"
                                   f"{bb(40)}[ moleculetype ]\nPOPC 1\n[ atoms ]\n1 Q5 1 POPC PO4 1 0\n"
                                   "[ molecules ]\nPROT 1\nBELT_0 2\nPOPC 48\n")
    with open(gmx / "step5_input.gro", "w") as fh:
        fh.write(f"x\n{len(xyz)}\n" + "".join("%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n" % (1, "X", "B", 1, *(p + 7))
                                              for p in xyz) + "14.0 14.0 14.0\n")
    (gmx / "step7_production.xtc").write_text("x")
    (tmp_path / "spec.resolved.yaml").write_text(mkspec().to_yaml())
    (tmp_path / ".mdbuddy_state.json").write_text(json.dumps({"protein_molecules": [["PROT", 1]],
                                                              "cg_molecules": [["BELT_0", 2]]}))

    def play(change):
        def frames(traj, atoms):
            out = []
            for k in range(20):  # turns over and drifts across the box
                a = 0.15 * k
                R = np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])
                out.append((change(xyz.copy(), k) @ R.T + 7 + [0.5 * k, 0, 0.3 * k])[atoms] % 14)
            return np.arange(20) * 1000.0, out, np.full((20, 3), 14.0)
        monkeypatch.setattr(analyse, "_frames", frames)
        return analyse.analyse(tmp_path)
    r = play(lambda x, k: x)
    assert r["warnings"] == [] and r["nanodisc"]["lipids_escaped"] == 0 and r["nanodisc"]["lipids_flipped"] == 0
    assert r["thickness_nm"]["mean"] == pytest.approx(4, abs=0.01) and r["protein"]["tilt_deg"] == pytest.approx(0, abs=0.2)
    assert "no sign of a problem" in analyse.report(r) and "escaped" in analyse.report(r)

    def broken(x, k):
        if k > 5:
            x[-1] = (6.5, 0, 0)  # a lipid leaves
        return x
    assert "left the disc" in play(broken)["warnings"][0]

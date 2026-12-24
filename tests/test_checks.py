"""Spec validation: wrong types, units and typos are caught before anything runs."""

import pytest

from mdbuddy import checks, spec


def problems(**kw):
    kw.setdefault("name", "x")
    kw.setdefault("protein", {"id": "1bl8"})
    try:
        spec.from_dict(kw)
    except spec.SpecError as exc:
        return exc.problems
    return []


@pytest.mark.parametrize("section, bad, expect", [
    ("simulation", {"temperature": "warm"}, "temperature: 'warm' should be a number"),
    ("simulation", {"temperature": 37}, "K, not Celsius"),
    ("simulation", {"temperature": float("nan")}, "temperature"),
    ("simulation", {"production_ns": True}, "production_ns"),
    ("simulation", {"timestep_fs": 0}, "timestep_fs"),
    ("solvent", {"salt_molarity": 150}, "not mM"),
    ("membrane", {"apl": 60}, "not Angstrom"),
    ("membrane", {"lipid_apl": {"POPC": 65}}, "not Angstrom"),
    ("membrane", {"box": [2, 10, 10]}, "too small"),
    ("membrane", {"lipid_padding": 0.1}, "periodic copy"),
    ("membrane", {"min_box_z": "x"}, "min_box_z"),
    ("membrane", {"lipids": {"POPC": "a"}}, "ratio"),
    ("coarse_grain", {"elastic": {"force": "strong"}}, "elastic.force"),
    ("coarse_grain", {"elastic": {"lower": 1.0, "upper": 0.9}}, "must be smaller"),
    ("coarse_grain", {"elastic": 700}, "should be a section"),
    ("coarse_grain", {"go": {"epsilon": -3}}, "go.epsilon"),
    ("coarse_grain", {"dssp": 3}, "should be text"),
    ("protein", {"id": 1e10}, "in quotes"),
    ("protein", {"id": "kcsa"}, "not a PDB ID"),
    ("protein", {"id": "1bl8", "chains": [1, 2]}, "protein.chains"),
    ("protein", {"id": "1bl8", "chains": "A"}, "protein.chains"),
    ("self_assembly", {"restrain_protein": "yes please"}, "true or false"),
    ("forcefield_files", {"extra_itps": "my.itp"}, "extra_itps"),
])
def test_wrong_values_are_explained(section, bad, expect):
    found = problems(**{section: bad})
    assert len(found) == 1 and expect in found[0], found


def test_wrong_sections():
    assert "coarse_grain: 'martini3' should be a section" in problems(coarse_grain="martini3")[0]
    assert problems(membrane=None) == []  # an empty section means the defaults
    assert "seed" in problems(seed="abc")[0]


def test_all_problems_are_listed_at_once():
    found = problems(simulation={"temperature": 37, "output_ps": 501}, membrane={"apl": 60}, seed=-1)
    assert len(found) == 4, found


def test_typos_get_a_suggestion():
    assert "did you mean 'membrane.lipids'" in problems(membrane={"lipid": {"POPC": 1}})[0]
    assert problems(membrane={"zzz": 1}) == ["unknown key 'membrane.zzz'"]


def test_broken_yaml_is_a_spec_error(tmp_path):
    (tmp_path / "s.yaml").write_text("name: x\nprotein: {id: 1bl8\n")
    with pytest.raises(spec.SpecError, match="not valid YAML"):
        spec.load(tmp_path / "s.yaml")


def test_every_number_in_the_defaults_is_checked():
    def walk(d, prefix=""):
        for k, v in d.items():
            if isinstance(v, dict):
                yield from walk(v, f"{prefix}{k}.")
            elif isinstance(v, (int, float)) and not isinstance(v, bool):
                yield f"{prefix}{k}"
    missing = set(walk(spec.DEFAULTS)) - set(checks.NUMBERS) - {"mdbuddy", "membrane.lipids.POPC"}
    assert missing == set()

"""What to cite for an all-atom build."""

from __future__ import annotations

from ..citations import REFS as SHARED
from .chemistry import PHOSPHO

REFS = {
    "ff19SB": "Tian et al. (2020) ff19SB: amino-acid-specific protein backbone parameters trained against quantum mechanics "
              "energy surfaces in solution. J. Chem. Theory Comput. 16, 528-552. doi:10.1021/acs.jctc.9b00591",
    "ff14SB": "Maier et al. (2015) ff14SB: improving the accuracy of protein side chain and backbone parameters from ff99SB. "
              "J. Chem. Theory Comput. 11, 3696-3713. doi:10.1021/acs.jctc.5b00255",
    "ff15ipq": "Debiec et al. (2016) Further along the road less traveled: AMBER ff15ipq. J. Chem. Theory Comput. 12, "
               "3926-3947. doi:10.1021/acs.jctc.6b00567",
    "fb15": "Wang et al. (2017) Building a more predictive protein force field: AMBER-FB15. J. Phys. Chem. B 121, 4023-4039. "
            "doi:10.1021/acs.jpcb.7b02320",
    "charmm36m": "Huang et al. (2017) CHARMM36m: an improved force field for folded and intrinsically disordered proteins. "
                 "Nat. Methods 14, 71-73. doi:10.1038/nmeth.4067",
    "tip3p": "Jorgensen et al. (1983) Comparison of simple potential functions for simulating liquid water. J. Chem. Phys. 79, "
             "926-935. doi:10.1063/1.445869",
    "opc": "Izadi et al. (2014) Building water models: a different approach. J. Phys. Chem. Lett. 5, 3863-3871. "
           "doi:10.1021/jz501780a",
    "opc3": "Izadi & Onufriev (2016) Accuracy limit of rigid 3-point water models. J. Chem. Phys. 145, 074501. "
            "doi:10.1063/1.4960175",
    "spce": "Berendsen et al. (1987) The missing term in effective pair potentials. J. Phys. Chem. 91, 6269-6271. "
            "doi:10.1021/j100308a038",
    "spceb": "Takemura & Kitao (2012) Water model tuning for improved reproduction of rotational diffusion and NMR spectral "
             "density. J. Phys. Chem. B 116, 6279-6287. doi:10.1021/jp301100g",
    "tip4pew": "Horn et al. (2004) Development of an improved four-site water model for biomolecular simulations: TIP4P-Ew. "
               "J. Chem. Phys. 120, 9665-9678. doi:10.1063/1.1683075",
    "fb_water": "Wang et al. (2014) Building force fields: an automatic, systematic, and reproducible approach. "
                "J. Phys. Chem. Lett. 5, 1885-1891. doi:10.1021/jz500737m",
    "lipid21_sphingomyelin": "Sphingomyelin in Lipid21 follows the CHARMM36 parameters: Venable et al. (2014) CHARMM "
                             "all-atom additive force field for sphingomyelin. Biophys. J. 107, 134-145. "
                             "doi:10.1016/j.bpj.2014.05.034",
    "lipid21": "Dickson et al. (2022) Lipid21: complex lipid membrane simulations with AMBER. J. Chem. Theory Comput. 18, "
               "1726-1736. doi:10.1021/acs.jctc.1c01217",
    "c36_lipids": "Klauda et al. (2010) Update of the CHARMM all-atom additive force field for lipids: validation on six lipid "
                  "types. J. Phys. Chem. B 114, 7830-7843. doi:10.1021/jp101759q",
    "c36_cholesterol": "Lim et al. (2012) Update of the cholesterol force field parameters in CHARMM. J. Phys. Chem. B 116, "
                       "203-210. doi:10.1021/jp207925m",
    "c36_sphingomyelin": "Venable et al. (2014) CHARMM all-atom additive force field for sphingomyelin: elucidation of hydrogen "
                         "bonding and of positive curvature. Biophys. J. 107, 134-145. doi:10.1016/j.bpj.2014.05.034",
    "c36_dna": "Hart et al. (2012) Optimization of the CHARMM additive force field for DNA: improved treatment of the BI/BII "
               "conformational equilibrium. J. Chem. Theory Comput. 8, 348-362. doi:10.1021/ct200723y",
    "c36_rna": "Denning et al. (2011) Impact of 2'-hydroxyl sampling on the conformational properties of RNA: update of the "
               "CHARMM all-atom additive force field for RNA. J. Comput. Chem. 32, 1929-1943. doi:10.1002/jcc.21777",
    "gaff": "Wang et al. (2004) Development and testing of a general Amber force field. J. Comput. Chem. 25, 1157-1174. "
            "doi:10.1002/jcc.20035",
    "am1bcc": "Jakalian et al. (2002) Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II. "
              "J. Comput. Chem. 23, 1623-1641. doi:10.1002/jcc.10128",
    "cgenff": "Vanommeslaeghe et al. (2010) CHARMM general force field: a force field for drug-like molecules compatible with "
              "the CHARMM all-atom additive biological force fields. J. Comput. Chem. 31, 671-690. doi:10.1002/jcc.21367",
    "cgenff_typing": "Vanommeslaeghe & MacKerell (2012) Automation of the CHARMM General Force Field (CGenFF) I: bond perception "
                     "and atom typing. J. Chem. Inf. Model. 52, 3144-3154. doi:10.1021/ci300363c",
    "cgenff_charges": "Vanommeslaeghe et al. (2012) Automation of the CHARMM General Force Field (CGenFF) II: assignment of bonded "
                      "parameters and partial atomic charges. J. Chem. Inf. Model. 52, 3155-3168. doi:10.1021/ci3003649",
    "OL21": "Zgarbova et al. (2021) Z-DNA as a touchstone for additive empirical force fields. J. Chem. Theory Comput. 17, "
            "6292-6301. doi:10.1021/acs.jctc.1c00697",
    "OL15": "Zgarbova et al. (2015) Refinement of the sugar-phosphate backbone torsion beta for AMBER force fields. "
            "J. Chem. Theory Comput. 11, 5723-5736. doi:10.1021/acs.jctc.5b00716",
    "bsc1": "Ivani et al. (2016) Parmbsc1: a refined force field for DNA simulations. Nat. Methods 13, 55-58. "
            "doi:10.1038/nmeth.3658",
    "OL3": "Zgarbova et al. (2011) Refinement of the Cornell et al. nucleic acids force field based on reference quantum "
           "chemical calculations of glycosidic torsion profiles. J. Chem. Theory Comput. 7, 2886-2902. doi:10.1021/ct200162x",
    "propka": "Olsson et al. (2011) PROPKA3: consistent treatment of internal and surface residues in empirical pKa "
              "predictions. J. Chem. Theory Comput. 7, 525-537. doi:10.1021/ct100578z",
    "packmol_memgen": "Schott-Verdugo & Gohlke (2019) PACKMOL-Memgen: a simple-to-use, generalized workflow for "
                      "membrane-protein-lipid-bilayer system building. J. Chem. Inf. Model. 59, 2522-2528. "
                      "doi:10.1021/acs.jcim.9b00269",
    "packmol": "Martinez et al. (2009) PACKMOL: a package for building initial configurations for molecular dynamics "
               "simulations. J. Comput. Chem. 30, 2157-2164. doi:10.1002/jcc.21224",
    "ambertools": "Case et al. (2023) AmberTools. J. Chem. Inf. Model. 63, 6183-6191. doi:10.1021/acs.jcim.3c01153",
    "parmed": "Shirts et al. (2017) Lessons learned from comparing molecular dynamics engines on the SAMPL5 dataset. "
              "J. Comput. Aided Mol. Des. 31, 147-161. doi:10.1007/s10822-016-9977-1 (ParmEd)",
    "split": "Machado & Pantano (2020) Split the charge difference in two! A rule of thumb for adding proper amounts of ions in "
             "MD simulations. J. Chem. Theory Comput. 16, 1367-1372. doi:10.1021/acs.jctc.9b00953",
    "glycam06": "Kirschner et al. (2008) GLYCAM06: a generalizable biomolecular force field. Carbohydrates. "
                "J. Comput. Chem. 29, 622-655. doi:10.1002/jcc.20820 (the 06j parameter set is the current one)",
    "hmr": "Hopkins et al. (2015) Long-time-step molecular dynamics through hydrogen mass repartitioning. J. Chem. Theory "
           "Comput. 11, 1864-1874. doi:10.1021/ct5010406",
}


def for_spec(spec, cx) -> list[str]:
    names = {a.resname for a in cx.polymer}
    charmm = spec.family == "charmm"
    water = spec.ff["water"]
    keys = [spec.ff["protein"], "fb_water" if water.endswith("fb") else water]
    if names & {"DA", "DC", "DG", "DT"}:
        keys.append("c36_dna" if charmm else spec.ff["dna"])
    if names & {"A", "C", "G", "U"} and (charmm or spec.ff["rna"] in REFS):
        keys.append("c36_rna" if charmm else spec.ff["rna"])
    if spec.is_membrane:
        lipids = {name for side in spec.leaflets.values() for name in side}
        keys.append("c36_lipids" if charmm else "lipid21")
        if charmm and "CHL1" in lipids:
            keys.append("c36_cholesterol")
        if lipids & {"PSM", "SSM", "ASM", "LSM", "OSM"}:
            keys.append("c36_sphingomyelin" if charmm else "lipid21_sphingomyelin")
        keys += ["packmol_memgen", "packmol"] + (["opm"] if spec.structure["source"] == "opm" else [])
    if cx.glycans:
        keys.append("glycam06")
    if spec.ligands and charmm:
        keys += ["cgenff", "cgenff_typing", "cgenff_charges"]
    elif spec.ligands:
        keys += ["gaff"] + (["am1bcc"] if any(not (lig.get("qm") or {}).get("charges") for lig in spec.ligands) else [])
    keys += ["propka", "split"] + ([] if charmm else ["ambertools"]) + ["parmed", "openmm"]
    if spec.sim["timestep_fs"] == 4:
        keys.append("hmr")
    if "gromacs" in spec.engines:
        keys.append("gromacs")
    out = [REFS.get(k) or SHARED[k] for k in dict.fromkeys(keys)]
    if names & set(PHOSPHO):
        out.append("Phosphorylated residues: see the header of the leaprc.phosaa file in AmberTools for the reference")
    if any(lig.get("qm") for lig in spec.ligands):
        out.append("Ligand parameters from quantum chemistry: cite the programs and the method that made them")
    return out

"""Single-point energy of the finished system in every engine, to prove that the files say the same.

usage: python energies.py energies.json      (written by MDBuddy)

All engines get the same cut-off, PME accuracy and no long-range LJ correction. The LJ energy is cut off plainly here,
also for CHARMM: GROMACS' force switch is not the same function as CHARMM's, which AMBER and OpenMM use, and the two differ
by about 0.01 kJ/mol per water molecule. This is about the parameters in the files, which have to agree exactly.
The energies are grouped so that they can be compared: engines split them differently (e.g. Urey-Bradley
terms, 1-4 pairs).
"""
import json
import os
import re
import subprocess
import sys

cfg = json.load(open(sys.argv[1]))
rc = cfg["cutoff_nm"]
result = {}


def run(cmd, log, output=None, **kw):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, **kw)
    open(log, "w").write(p.stdout)
    if p.returncode:
        if output and os.path.exists(output):  # sander explains itself in its output file
            p.stdout += open(output).read()
        sys.exit(f"ENERGY ERROR: {cmd[0].split('/')[-1]} {cmd[1]} failed:\n" + "\n".join(p.stdout.splitlines()[-25:]))
    return p.stdout


def gromacs():
    mdp = {"integrator": "md", "nsteps": 0, "cutoff-scheme": "Verlet", "rlist": rc, "verlet-buffer-tolerance": -1,
           "coulombtype": "PME", "rcoulomb": rc, "coulomb-modifier": "None", "fourierspacing": 0.08, "pme-order": 6,
           "ewald-rtol": 1e-6, "vdwtype": "Cut-off", "rvdw": rc, "vdw-modifier": "None", "DispCorr": "no",
           "constraints": "none", "continuation": "yes", "nstcalcenergy": 1, "nstenergy": 1}
    open("energies.mdp", "w").write("".join(f"{k} = {v}\n" for k, v in mdp.items()))
    gmx, d = cfg["gmx"], cfg["files"]
    run([gmx, "grompp", "-f", "energies.mdp", "-c", d["gro"], "-p", d["top"], "-o", "e.tpr", "-po", "e.mdout.mdp"],
        "gromacs_grompp.log")
    run([gmx, "mdrun", "-deffnm", "e", "-ntmpi", "1", "-nb", "cpu"], "gromacs_mdrun.log")
    terms = "\n".join(["Bond", "Angle", "U-B", "Proper-Dih.", "Per.-Imp.-Dih.", "Improper-Dih.", "CMAP-Dih.", "LJ-14",
                       "Coulomb-14", "LJ-(SR)", "Coulomb-(SR)", "Coul.-recip."])
    text = run([gmx, "energy", "-f", "e.edr", "-o", "e.xvg"], "gromacs_energy.log", input=terms + "\n\n")
    e = {m.group(1).strip(): float(m.group(2)) for m in re.finditer(r"^(\S.{0,23}?)\s{2,}(-?[\d.e+]+) ", text, re.M)}
    # a force field need not have every kind of term: CHARMM36 gives every angle a Urey-Bradley term, and
    # then GROMACS reports no plain "Angle" at all. What must not happen is a term going missing silently.
    for need in (["Bond"], ["Angle", "U-B"], ["Proper Dih.", "Improper Dih.", "CMAP Dih."], ["LJ-14"],
                 ["Coulomb-14"], ["LJ (SR)"], ["Coulomb (SR)"], ["Coul. recip."]):
        if not any(name in e for name in need):
            sys.exit(f"ENERGY ERROR: GROMACS reported none of {', '.join(need)}; see gromacs_energy.log")
    g = lambda *names: sum(e.get(n, 0.0) for n in names)
    return {"bonds and angles": g("Bond", "Angle", "U-B"), "dihedrals": g("Proper Dih.", "Per. Imp. Dih.", "Improper Dih."),
            "correction maps": g("CMAP Dih."),
            "nonbonded": g("LJ-14", "Coulomb-14", "LJ (SR)", "Coulomb (SR)", "Coul. recip.")}


def amber():
    grid = " ".join(f"nfft{i + 1}={n}," for i, n in enumerate(cfg["grid"]))
    open("energies.in", "w").write("single point\n&cntrl\n imin=0, nstlim=0, irest=0, ntx=1, ntb=1, ntpr=1, ntc=1, ntf=1, "
                                   f"ntt=0, tempi=0.0,\n cut={rc * 10},\n/\n&ewald\n vdwmeth=0, dsum_tol=1e-6, "
                                   f"order=6, {grid}\n/\n")
    d = cfg["files"]
    run([cfg["sander"], "-O", "-i", "energies.in", "-p", d["prmtop"], "-c", d["rst7"], "-o", "amber.out", "-r", "e.rst7",
         "-x", "e.nc", "-inf", "e.info"], "amber.log", output="amber.out")
    out = open("amber.out").read()
    out = out[out.index(" NSTEP ="):]
    out = out[:out.index("----")] if "----" in out else out[:1500]
    e = {}
    for m in re.finditer(r"(BOND|ANGLE|DIHED|UB|IMP|CMAP|1-4 NB|1-4 EEL|VDWAALS|EELEC)\s*=\s*(\S+)", out):
        if set(m.group(2)) == {"*"}:  # a number too large for its column: atoms are on top of each other
            sys.exit(f"ENERGY ERROR: AMBER prints {m.group(1)} as '{m.group(2)}', a number too large for its column. "
                     "The system has overlapping atoms; see amber.out")
        e.setdefault(m.group(1), float(m.group(2)) * 4.184)
    missing = {"BOND", "ANGLE", "DIHED", "1-4 NB", "1-4 EEL", "VDWAALS", "EELEC"} - set(e)
    if missing:
        sys.exit(f"ENERGY ERROR: AMBER did not report {', '.join(sorted(missing))}; see amber.out")
    g = lambda *names: sum(e.get(n, 0.0) for n in names)
    return {"bonds and angles": g("BOND", "ANGLE", "UB"), "dihedrals": g("DIHED", "IMP"), "correction maps": g("CMAP"),
            "nonbonded": g("1-4 NB", "1-4 EEL", "VDWAALS", "EELEC")}


def openmm():
    import openmm as mm
    from openmm import app, unit
    sys.path.insert(0, cfg["openmm_dir"])
    from openmm_system import make_system
    system, positions, _ = make_system(cfg["openmm_dir"], constraints=False, ewald_tolerance=1e-6, dispersion=False,
                                       switch=False)
    groups = {"HarmonicBondForce": "bonds and angles", "HarmonicAngleForce": "bonds and angles",
              "PeriodicTorsionForce": "dihedrals", "CustomTorsionForce": "dihedrals", "RBTorsionForce": "dihedrals",
              "CMAPTorsionForce": "correction maps"}
    out = {"bonds and angles": 0.0, "dihedrals": 0.0, "correction maps": 0.0, "nonbonded": 0.0}
    for i, f in enumerate(system.getForces()):
        f.setForceGroup(i)
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("CPU"))
    context.setPositions(positions)
    context.computeVirtualSites()
    for i, f in enumerate(system.getForces()):
        e = context.getState(getEnergy=True, groups={i}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        out[groups.get(type(f).__name__, "nonbonded")] += e
    return out


for engine in cfg["engines"]:
    result[engine] = {k: round(v, 2) for k, v in {"gromacs": gromacs, "amber": amber, "openmm": openmm}[engine]().items()}
json.dump(result, open("energies_result.json", "w"), indent=1)
print(json.dumps(result, indent=1))

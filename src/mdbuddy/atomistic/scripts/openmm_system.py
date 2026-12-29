"""The OpenMM system for this folder; used by run_openmm.py and by MDBuddy's energy check."""
import json
import os

import openmm as mm
from openmm import app, unit

nm = unit.nanometer


def _read_gro(name):
    """(positions, box vectors). OpenMM's own reader only knows files with three decimals."""
    lines = open(name).read().splitlines()
    n = int(lines[1])
    points = [i for i, c in enumerate(lines[2][20:]) if c == "."]
    width = points[1] - points[0]
    xyz = [[float(l[20 + k * width:20 + (k + 1) * width]) for k in range(3)] for l in lines[2:2 + n]]
    b = [float(v) for v in lines[2 + n].split()] + [0.0] * 6
    # OpenMM wants no component above half of the diagonal one. A truncated octahedron is exactly there, so that the
    # rounding of the file (1e-5 nm) can put it on the wrong side.
    for i, diagonal in ((5, 0), (7, 0), (8, 1)):
        half = b[diagonal] / 2
        if half < abs(b[i]) < half + 5e-5:
            b[i] = half if b[i] > 0 else -half
    box = [mm.Vec3(b[0], b[3], b[4]), mm.Vec3(b[5], b[1], b[6]), mm.Vec3(b[7], b[8], b[2])]
    return [mm.Vec3(*p) for p in xyz] * nm, box * nm


def _force_switch(system, r_on, r_off):
    """CHARMM's LJ force switch, which OpenMM lacks: replaces the LJ part of the standard forces."""
    old = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    custom = next((f for f in system.getForces() if isinstance(f, mm.CustomNonbondedForce)), None)
    on3, off3, on6, off6 = r_on ** 3, r_off ** 3, r_on ** 6, r_off ** 6
    ka, kb = off6 / (off6 - on6), off3 / (off3 - on3)
    shift = (f"select(step(r-{r_on}), A*{ka}*(1/r^6-{1 / off6})^2 - B*{kb}*(1/r^3-{1 / off3})^2, "
             f"A/r^12 - B/r^6 - A/{on6 * off6} + B/{on3 * off3})")
    if custom is not None:  # GromacsTopFile with NBFIX: tables of sqrt(A) and B per pair of atom types
        text = custom.getEnergyFunction().replace(" ", "")
        if not text.startswith("(a/r6)^2-b/r6;"):
            raise RuntimeError(f"unexpected LJ expression in this OpenMM version: {text}")
        custom.setEnergyFunction(f"{shift}; A=a^2; B=b; a=acoef(type1, type2); b=bcoef(type1, type2)")
        return
    custom = mm.CustomNonbondedForce(f"{shift}; A=4*eps*sig^12; B=4*eps*sig^6; sig=0.5*(sigma1+sigma2); "
                                     "eps=sqrt(epsilon1*epsilon2)")
    custom.addPerParticleParameter("sigma")
    custom.addPerParticleParameter("epsilon")
    for i in range(old.getNumParticles()):
        q, sigma, epsilon = old.getParticleParameters(i)
        custom.addParticle([sigma, epsilon])
        old.setParticleParameters(i, q, sigma, 0.0)
    for i in range(old.getNumExceptions()):
        a, b, *_ = old.getExceptionParameters(i)
        custom.addExclusion(a, b)
    custom.setNonbondedMethod(custom.CutoffPeriodic)
    custom.setCutoffDistance(r_off)
    system.addForce(custom)


def make_system(folder, constraints=True, ewald_tolerance=5e-4, dispersion=None, switch=True):
    """(system, positions, topology) from the files in this folder, with the settings in settings.json."""
    path = lambda name: os.path.join(folder, name)
    cfg = json.load(open(path("settings.json")))
    options = {"nonbondedMethod": app.PME, "nonbondedCutoff": cfg["cutoff_nm"] * nm, "ewaldErrorTolerance": ewald_tolerance,
               "constraints": app.HBonds if constraints else None, "rigidWater": True}
    if cfg["family"] == "amber":
        crd = app.AmberInpcrdFile(path("system.rst7"))
        top = app.AmberPrmtopFile(path("system.prmtop"), periodicBoxVectors=crd.boxVectors)
        system = top.createSystem(**options)  # hydrogen masses are already in the prmtop
        positions = crd.positions
    else:
        positions, box = _read_gro(path("system.gro"))
        top = app.GromacsTopFile(path("system.top"), periodicBoxVectors=box)
        if cfg["timestep_fs"] > 2 and constraints:
            options["hydrogenMass"] = 3.024 * unit.amu
        system = top.createSystem(**options)
    if cfg["switch_nm"] and switch:
        _force_switch(system, cfg["switch_nm"], cfg["cutoff_nm"])
    correction = cfg["dispersion_correction"] if dispersion is None else dispersion
    for f in system.getForces():
        if isinstance(f, mm.NonbondedForce):
            f.setUseDispersionCorrection(correction)
        elif isinstance(f, mm.CustomNonbondedForce):
            f.setUseLongRangeCorrection(correction)
    return system, positions, top.topology

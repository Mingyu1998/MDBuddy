"""GROMACS .mdp files for Martini membrane systems.

Parameters follow the lab's Martini input files (DJ004/MolDynamics_gromacs,
MDP_files/CGMD_*.mdp) and the Martini recommendations for GROMACS (de Jong
et al., Comput. Phys. Commun. 2016): Verlet lists, reaction field with
epsilon_r = 15 / epsilon_rf = 0, 1.1 nm cut-offs, v-rescale, semi-isotropic
pressure coupling. Every line and every deviation from the lab files is
explained in skills/mdbuddy/references/mdp_parameters.md.

Protocol: minimisation with flexible bonds -> minimisation with constraints ->
NPT equilibration with a growing time step and shrinking backbone restraints
(as in CHARMM-GUI Martini Maker) -> NPT production.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, replace
from typing import Optional

PROD_DT = 0.020  # ps
NSTCALCENERGY = 100  # GROMACS default; nstenergy/nstlog must be multiples of it


@dataclass(frozen=True)
class Stage:
    name: str  # file stem, e.g. step6.2_equilibration
    title: str
    integrator: str
    nsteps: int
    dt: Optional[float]  # ps
    posres_fc: Optional[float]  # kJ/mol/nm^2, None = no restraints
    pcoupl: Optional[str]
    gen_vel: bool = False
    flexible: bool = False  # -DFLEXIBLE: harmonic bonds instead of constraints
    pcoupltype: str = "semiisotropic"


EQUILIBRATION_STANDARD = (
    Stage("step6.0_minimization", "Energy minimisation, flexible bonds", "steep", 5000, None, 1000.0,
          None, flexible=True),
    Stage("step6.1_minimization", "Energy minimisation, constraints", "steep", 5000, None, 1000.0, None),
    Stage("step6.2_equilibration", "NPT, dt 2 fs", "md", 25000, 0.002, 1000.0, "C-rescale", gen_vel=True),
    Stage("step6.3_equilibration", "NPT, dt 5 fs", "md", 25000, 0.005, 500.0, "C-rescale"),
    Stage("step6.4_equilibration", "NPT, dt 10 fs", "md", 25000, 0.010, 250.0, "C-rescale"),
    Stage("step6.5_equilibration", "NPT, dt 15 fs", "md", 25000, 0.015, 100.0, "C-rescale"),
    Stage("step6.6_equilibration", "NPT, dt 20 fs", "md", 25000, 0.020, 50.0, "C-rescale"),
    Stage("step6.7_equilibration", "NPT, dt 20 fs, 5 ns", "md", 250000, 0.020, 10.0, "C-rescale"),
)


def production_stage(production_ns: float, dt: float = PROD_DT) -> Stage:
    nsteps = int(round(production_ns * 1000.0 / dt))
    return Stage("step7_production", f"NPT production, {production_ns:g} ns", "md", nsteps, dt, None,
                 "Parrinello-Rahman")


def cap_timestep(stage_list: list[Stage], dt_max: float) -> list[Stage]:
    """Clamp every MD stage to dt_max, keeping each stage's duration (so nsteps goes up).

    Martini runs at 20 fs, but a topology whose bonds are stiffer than that allows has to be
    integrated with a smaller step (simulation.timestep_fs). Minimisations have no dt.
    """
    out = []
    for st in stage_list:
        if st.dt is not None and st.dt > dt_max + 1e-12:
            # the title goes into the mdp header and the folder README, so it must name the new dt
            title = re.sub(r"dt [\d.]+ fs", f"dt {dt_max * 1000:g} fs", st.title)
            out.append(replace(st, dt=dt_max, nsteps=int(round(st.nsteps * st.dt / dt_max)),
                               title=title))
        else:
            out.append(st)
    return out


def self_assembly_stages(spec) -> list[Stage]:
    """Protein + randomly placed lipids + water: minimise, short equilibration, then a long run.

    Isotropic pressure coupling because the bilayer orientation is not known until it forms;
    C-rescale gives a correct ensemble and copes with the large volume change of assembly.
    The protein backbone stays restrained (if self_assembly.restrain_protein) so the lipids
    assemble around a fixed protein, as in the Sansom-lab self-assembly protocol.
    """
    sa = spec.data["self_assembly"]
    fc = float(spec.cg["posres_force"]) if sa["restrain_protein"] else None
    run = int(round(float(sa["run_ns"]) * 1000.0 / PROD_DT))
    return [
        Stage("step6.0_minimization", "Energy minimisation, flexible bonds", "steep", 5000, None, 1000.0,
              None, flexible=True),
        Stage("step6.1_minimization", "Energy minimisation, constraints", "steep", 5000, None, 1000.0,
              None),
        Stage("step6.2_equilibration", "NPT (isotropic), dt 10 fs", "md", 50000, 0.010, 1000.0, "C-rescale",
              gen_vel=True, pcoupltype="isotropic"),
        Stage("step7_self_assembly", f"Self-assembly, {float(sa['run_ns']):g} ns", "md", run, PROD_DT, fc,
              "C-rescale", pcoupltype="isotropic"),
    ]


def stages(spec) -> list[Stage]:
    dt = float(spec.sim["timestep_fs"]) / 1000.0
    if spec.protein["orientation"] == "self_assembly":
        return cap_timestep(self_assembly_stages(spec), dt)
    ladder = cap_timestep([*EQUILIBRATION_STANDARD,
                           production_stage(float(spec.sim["production_ns"]), dt)], dt)
    if spec.is_nanodisc:  # the disc tumbles, so no box direction is special
        ladder = [replace(st, pcoupltype="isotropic") for st in ladder]
    return ladder


def production_output_steps(output_ps: float, dt: float = PROD_DT) -> int:
    steps = int(round(output_ps / dt))
    if steps <= 0 or steps % NSTCALCENERGY:
        raise ValueError(f"simulation.output_ps must be a positive multiple of "
                         f"{NSTCALCENERGY * dt:g} ps (got {output_ps})")
    return steps


RLIST = 1.35  # nm
LIST_LIFETIME = 0.4  # ps: 20 steps of 20 fs


def pair_list_steps(dt: float) -> int:
    """Steps between pair-list updates: 20, or 10 above 20 fs so that a list is never older than
    LIST_LIFETIME, the age its 0.25 nm buffer is meant for."""
    return 20 if 20 * dt <= LIST_LIFETIME + 1e-9 else 10


Row = tuple  # (key, value) or (key, value, comment)


def _block(title: str, rows: list[Row]) -> list[str]:
    out = [f"; {title}"]
    for row in rows:
        key, value = row[0], row[1]
        line = f"{key:<24} = {value}"
        if len(row) > 2 and row[2]:
            line = f"{line:<52} ; {row[2]}"
        out.append(line)
    out.append("")
    return out


def title(stage: Stage, flexible_available: bool = True) -> str:
    """The stage description to write into the mdp header and the folder README.

    The two minimisations differ only by -DFLEXIBLE, so where no itp defines a FLEXIBLE
    block (every Martini 2 build) they are the same minimisation run twice and neither
    "flexible bonds" nor "constraints" distinguishes them. Harmless - the second one
    converges immediately - but it must not be described as something it is not.
    """
    if stage.integrator == "steep" and not flexible_available:
        return "Energy minimisation"
    return stage.title


def render(stage: Stage, spec, posres_enabled: bool, flexible_available: bool = True) -> str:
    """Write one stage's mdp.

    ``flexible_available`` says whether any itp in the build has an ``#ifdef FLEXIBLE``
    block. If none has, -DFLEXIBLE must not be written: grompp treats an unused -D macro
    as a warning, which fails the build's own ``-maxwarn 0`` check. The Martini 2 force
    fields have no FLEXIBLE blocks at all.
    """
    sim = spec.sim
    tc_groups = sim["coupling_groups"]
    comm_groups = sim["comm_groups"]
    temp = float(sim["temperature"])
    pressure = float(sim["pressure"])
    is_em = stage.integrator == "steep"
    restrained = posres_enabled and stage.posres_fc is not None

    lines = [
        f"; {stage.name}.mdp - {title(stage, flexible_available)}",
        f"; Generated by MDBuddy for '{spec.name}' ({spec.cg['forcefield']}).",
        "; Every parameter is explained in skills/mdbuddy/references/mdp_parameters.md",
        "",
    ]

    defines = []
    if restrained:
        defines += ["-DPOSRES", f"-DPOSRES_FC={stage.posres_fc:g}"]
    flexible = stage.flexible and flexible_available
    if flexible:
        defines.append("-DFLEXIBLE")
    run: list[Row] = [("define", " ".join(defines),
                       ("backbone restraints" if restrained else "")
                       + ("; " if restrained and flexible else "")
                       + ("harmonic bonds instead of constraints" if flexible else ""))]
    run += [("integrator", stage.integrator, "steepest descent" if is_em else "leap-frog"),
            ("nsteps", stage.nsteps, _duration(stage))]
    if is_em:
        run += [("emtol", 1000.0, "stop when Fmax < 1000 kJ/mol/nm"), ("emstep", 0.01, "initial step, nm"),
                ("comm-mode", "none", "nothing to remove in a minimisation; silences grompp's "
                                      "restraints + COM note")]
    else:
        run += [("dt", stage.dt, f"{stage.dt * 1000:g} fs"),
                ("nstcomm", 100, "remove centre-of-mass motion every 100 steps"),
                ("comm-mode", "Linear"),
                ("comm-grps", " ".join(comm_groups))]
    lines += _block("Run control", run)

    if is_em:
        out: list[Row] = [("nstxout", 0, "no .trr"), ("nstvout", 0), ("nstfout", 0),
                          ("nstlog", 1000), ("nstenergy", 1000),
                          ("nstxout-compressed", 1000), ("compressed-x-precision", 1000)]
    elif stage.name.startswith("step7"):
        n = production_output_steps(float(sim["output_ps"]), stage.dt or PROD_DT)
        every = f"every {n * (stage.dt or PROD_DT):g} ps"
        out = [("nstxout", 0, "no .trr (checkpoints are written anyway)"), ("nstvout", 0), ("nstfout", 0),
               ("nstlog", n, every), ("nstenergy", n, every),
               ("nstxout-compressed", n, every), ("compressed-x-precision", 100, "0.01 nm, enough for CG")]
    else:
        out = [("nstxout", 0, "no .trr"), ("nstvout", 0), ("nstfout", 0),
               ("nstlog", 5000), ("nstenergy", 1000),
               ("nstxout-compressed", 5000), ("compressed-x-precision", 100, "0.01 nm, enough for CG")]
    lines += _block("Output", out)

    fixed_list = not is_em and sim["pair_list"] == "fixed"
    nstlist = pair_list_steps(stage.dt) if fixed_list else 20
    search: list[Row] = [("cutoff-scheme", "Verlet"),
                         ("nstlist", nstlist, "" if fixed_list else "mdrun may increase this for performance"),
                         ("pbc", "xyz")]
    if fixed_list:
        search += [("verlet-buffer-tolerance", -1, "use rlist and nstlist as given (Kim et al. 2023)"),
                   ("rlist", RLIST, "nm; the automatic buffer can buckle large membranes")]
    else:
        search += [("verlet-buffer-tolerance", 0.005, "kJ/mol/ps per atom; GROMACS default")]
    lines += _block("Neighbour searching", search)
    lines += _block("Electrostatics and van der Waals (Martini)", [
        ("coulombtype", "reaction-field"),
        ("rcoulomb", 1.1, "nm"),
        ("epsilon_r", 15, "Martini relative dielectric (2.5 only with polarisable water)"),
        ("epsilon_rf", 0, "0 = infinity, Martini standard for reaction-field"),
        ("vdw-type", "cutoff"),
        ("vdw-modifier", "Potential-shift", "LJ shifted to zero at the cut-off"),
        ("rvdw", 1.1, "nm"),
    ])

    if not is_em:
        lines += _block("Temperature coupling", [
            ("tcoupl", "v-rescale"),
            ("tc-grps", " ".join(tc_groups)),
            ("tau-t", " ".join(["1.0"] * len(tc_groups)), "ps"),
            ("ref-t", " ".join([f"{temp:g}"] * len(tc_groups)), "K"),
        ])
        if stage.pcoupl == "Parrinello-Rahman":
            tau_p, why = 12.0, "ps; Parrinello-Rahman is more stable with a large tau-p"
        else:
            tau_p, why = 4.0, "ps; C-rescale: correct ensemble, robust to large volume changes"
        if stage.pcoupltype == "isotropic":
            pc: list[Row] = [
                ("pcoupl", stage.pcoupl),
                ("pcoupltype", "isotropic", "a disc in water has no fixed direction" if spec.is_nanodisc else
                 "no bilayer yet: its orientation is decided by the assembly"),
                ("tau-p", tau_p, why),
                ("compressibility", "3e-4", "bar^-1, Martini standard"),
                ("ref-p", f"{pressure:g}", "bar"),
            ]
        else:
            pc = [
                ("pcoupl", stage.pcoupl),
                ("pcoupltype", "semiisotropic", "x/y and z coupled separately for a bilayer"),
                ("tau-p", tau_p, why),
                ("compressibility", "3e-4 3e-4", "bar^-1, Martini standard"),
                ("ref-p", f"{pressure:g} {pressure:g}", "bar"),
            ]
        if restrained:
            pc.append(("refcoord-scaling", "com", "scale restraint reference with the box"))
        lines += _block("Pressure coupling", pc)
        if stage.gen_vel:
            lines += _block("Velocities", [
                ("gen-vel", "yes", "new velocities after minimisation"),
                ("gen-temp", f"{temp:g}"),
                ("gen-seed", spec.run_seed, "fixed seed from the spec (reproducible)"),
                ("continuation", "no"),
            ])
        else:
            lines += _block("Velocities", [("gen-vel", "no", "velocities from the previous stage"),
                                           ("continuation", "yes")])

    lines += _block("Bonds", [
        ("constraints", "none", "only the [ constraints ] written in the itps"),
        ("constraint-algorithm", "Lincs"),
        ("lincs-order", 8, "higher than default for vsite/constraint triangles (cholesterol) and EM"),
        ("lincs-iter", 2),
        ("lincs-warnangle", 30, "degrees, GROMACS default"),
    ])
    return "\n".join(lines)


def _duration(stage: Stage) -> str:
    if stage.dt is None:
        return "maximum number of minimisation steps"
    ns = stage.nsteps * stage.dt / 1000.0
    return f"{ns:g} ns" if ns >= 1 else f"{ns * 1000:g} ps"

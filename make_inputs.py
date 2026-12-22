#!/usr/bin/env python3
"""Write all inputs: runs/scan/<format>/PHI0_<angle>/phi_<angle>/ and runs/md/<case>/."""
import math
import pathlib
from cases import CHAIN, FORMATS, K, MD_CASES, chain, scan_cases

PARAMETER_FILE = "par_all27_prot_lipid.pot"  # copied from tests/Fist/sample_pot of CP2K into this folder


def psf(names, bonds, bends, impropers, torsions=()):
    def block(title, groups):
        numbers = [i for g in groups for i in g]
        width = 9 if title == "NTHETA" else 8  # numbers in one line of a PSF file
        lines = "".join("".join(f"{i:8d}" for i in numbers[n:n + width]) + "\n" for n in range(0, len(numbers), width))
        return f"{len(groups):8d} !{title}\n{lines}\n"
    atoms = "".join(f"{i:8d} MOL     1 MOL     {n:<4s} {n:<4s}   0.0000     1.000000 0\n" for i, n in enumerate(names, 1))
    return (f"PSF\n\n       1 !NTITLE\nNone\n\n{len(names):8d} !NATOM\n{atoms}\n" + block("NBOND", bonds) + block("NTHETA", bends)
            + block("NPHI", torsions) + block("NIMPHI", impropers) + block("NDON", []) + block("NNB", []) + block("NGRP", []))


def section(name, lines):
    return f"&{name}\n" + "".join(f"  {l}\n" for l in lines) + f"&END {name}\n"


def input_force_field(kinds, bonds, bends, impropers, charges=None):
    text = "".join(section("BOND", [f"ATOMS {a} {b}", f"K [kcalmol*angstrom^-2] {k}", f"R0 [angstrom] {r}"]) for a, b, k, r in bonds)
    text += "".join(section("BEND", [f"ATOMS {a} {b} {c}", f"K [kcalmol*rad^-2] {k}", f"THETA0 [deg] {t}"]) for a, b, c, k, t in bends)
    text += "".join(section("IMPROPER", ["ATOMS " + " ".join(names), f"KIND {kind}", f"K [kcalmol*rad^-2] {k}", f"PHI0 [deg] {p0}"])
                    for names, kind, k, p0 in impropers)
    pairs = [(a, b) for i, a in enumerate(kinds) for b in kinds[i:]]
    text += "&NONBONDED\n" + "".join(section("LENNARD-JONES", [f"ATOMS {a} {b}", "EPSILON 0.0", "SIGMA 1.0", "RCUT 5.0"])
                                     for a, b in pairs) + "&END NONBONDED\n"
    return text + charge_sections({kind: 0.0 for kind in kinds})


def charge_sections(charges):
    return "".join(section("CHARGE", [f"ATOM {kind}", f"CHARGE {q}"]) for kind, q in charges.items())


def charmm_file(bonds, bends, impropers, kinds):
    return ("BONDS\n" + "".join(f"{a} {b} {k} {r}\n" for a, b, k, r in bonds) + "\nANGLES\n"
            + "".join(f"{a} {b} {c} {k} {t}\n" for a, b, c, k, t in bends) + "\nIMPROPER\n"
            + "".join(" ".join(names) + f" {k} 0 {p0}\n" for names, _, k, p0 in impropers) + "\nNONBONDED\n"
            + "".join(f"{kind} 0.0 0.0 1.0\n" for kind in kinds) + "\nEND\n")


def write(folder, names, positions, force_field, topology, elements=None, md=False):
    folder.mkdir(parents=True, exist_ok=True)
    (folder/"run.psf").write_text(psf(names, *topology))
    motion = """&MOTION
  &MD
    ENSEMBLE NVE
    STEPS 4000
    TIMESTEP 0.25
    TEMPERATURE 300
    &PRINT
      &PROGRAM_RUN_INFO
        &EACH
          MD 1000
        &END EACH
      &END PROGRAM_RUN_INFO
    &END PRINT
  &END MD
  &PRINT
    &TRAJECTORY
      &EACH
        MD 20
      &END EACH
    &END TRAJECTORY
    &RESTART OFF
    &END RESTART
    &RESTART_HISTORY OFF
    &END RESTART_HISTORY
  &END PRINT
&END MOTION
"""
    coordinates = "".join(f"  {n} {x:.12f} {y:.12f} {z:.12f}\n" for n, (x, y, z) in zip(names, positions))
    kinds = "".join(f"&KIND {k}\n  ELEMENT {e}\n&END KIND\n" for k, e in (elements or {}).items())
    (folder/"run.inp").write_text(f"""&GLOBAL
  PROJECT run
  RUN_TYPE {"MD" if md else "ENERGY_FORCE"}
  PRINT_LEVEL LOW
&END GLOBAL
{motion if md else ""}&FORCE_EVAL
METHOD FIST
STRESS_TENSOR ANALYTICAL
{"" if md else '''&PRINT
  &FORCES
    NDIGITS 12
  &END FORCES
  &STRESS_TENSOR
  &END STRESS_TENSOR
&END PRINT
'''}&MM
&FORCEFIELD
{force_field}&END FORCEFIELD
&POISSON
  &EWALD
    EWALD_TYPE NONE
  &END EWALD
&END POISSON
&END MM
&SUBSYS
&CELL
  ABC 15 15 15
&END CELL
&COORD
{coordinates}&END COORD
{kinds}&TOPOLOGY
  CONNECTIVITY UPSF
  CONN_FILE_NAME run.psf
&END TOPOLOGY
&END SUBSYS
&END FORCE_EVAL
""")


def main():
    runs = pathlib.Path("runs")
    chain_topology = ([(1, 2), (2, 3), (3, 4)], [(1, 2, 3), (2, 3, 4)], [(1, 2, 3, 4)])
    f, c, n, h = CHAIN
    # scan: all other force constants are zero, so that the total energy is the improper energy
    bonds, bends = [(f, c, 0.0, 1.35), (c, n, 0.0, 1.30), (n, h, 0.0, 1.02)], [(f, c, n, 0.0, 115.0), (c, n, h, 0.0, 110.0)]
    for name, phi0, phi in scan_cases():
        kind, _, exchanged = FORMATS[name]
        folder = runs/"scan"/name/f"PHI0_{phi0}"/f"phi_{phi}"
        folder.mkdir(parents=True, exist_ok=True)
        impropers = [((f, c, h, n) if exchanged else (f, c, n, h), kind, K, phi0)]
        if kind is None:
            (folder/"run.prm").write_text(charmm_file(bonds, bends, impropers, CHAIN))
            force_field = "PARMTYPE CHM\nPARM_FILE_NAME run.prm\n" + charge_sections({k: 0.0 for k in CHAIN})
        else:
            force_field = input_force_field(CHAIN, bonds, bends, impropers)
        write(folder, CHAIN, chain(phi), force_field, chain_topology)
    # molecular dynamics
    bonds, bends = [(f, c, 300.0, 1.35), (c, n, 300.0, 1.30), (n, h, 340.0, 1.02)], [(f, c, n, 50.0, 115.0), (c, n, h, 50.0, 110.0)]
    for name in MD_CASES:
        folder = runs/"md"/name
        if name.startswith("chain_"):
            phi0 = int(name.split("_")[1])
            write(folder, CHAIN, chain(phi0 + 20), input_force_field(CHAIN, bonds, bends, [((f, c, n, h), "CHARMM", K, phi0)]),
                  chain_topology, md=True)
        elif name.startswith("CHBrCl"):
            names, t = ["Br", "Cl", "C", "H"], math.radians(120.0)
            positions = [(1.94*math.cos(t), -1.94*math.sin(t), 0.0), (1.76*math.cos(t), 1.76*math.sin(t), 0.0), (0.0, 0.0, 0.0), (1.09, 0.0, 0.0)]
            improper, numbers = ((("Br", "C", "Cl", "H"), "CHARMM", K, 180), (1, 3, 2, 4)) if name.endswith("180") else \
                                ((("C", "Br", "Cl", "H"), "CHARMM", K, 0), (3, 1, 2, 4))
            write(folder, names, positions,
                  input_force_field(names, [("C", "H", 340.0, 1.09), ("C", "Cl", 300.0, 1.76), ("C", "Br", 250.0, 1.94)],
                                    [("Br", "C", "H", 50.0, 120.0), ("Br", "C", "Cl", 50.0, 120.0), ("Cl", "C", "H", 50.0, 120.0)], [improper]),
                  ([(1, 3), (2, 3), (3, 4)], [(1, 3, 4), (1, 3, 2), (2, 3, 4)], [numbers]), md=True)
        else:
            x, y = 0.6675 + 1.10*math.cos(math.radians(60.0)), 1.10*math.sin(math.radians(60.0))
            names = ["C", "C", "HA", "HA", "HA", "HA"]
            positions = [(-0.6675, 0.0, 0.0), (0.6675, 0.0, 0.0), (-x, y, 0.0), (-x, -y, 0.0), (x, y, 0.0), (x, -y, 0.0)]
            write(folder, names, positions,
                  f"PARMTYPE CHM\nPARM_FILE_NAME ../../../{PARAMETER_FILE}\n" + charge_sections({"C": 0.0, "HA": 0.0}),
                  ([(1, 2), (1, 3), (1, 4), (2, 5), (2, 6)], [(2, 1, 3), (2, 1, 4), (3, 1, 4), (1, 2, 5), (1, 2, 6), (5, 2, 6)],
                   [(3, 4, 1, 2), (5, 6, 2, 1)], [(3, 1, 2, 5), (3, 1, 2, 6), (4, 1, 2, 5), (4, 1, 2, 6)]), elements={"C": "C", "HA": "H"}, md=True)


if __name__ == "__main__":
    main()

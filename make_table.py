#!/usr/bin/env python3
"""Read all outputs, write table_all_cases.md and print the counts.  Usage: make_table.py <results name> <results name>

The reference comes from the input alone, not from CP2K. Energy: prefactor*K*d^2, where d is the smallest difference between
phi and PHI0 (angles that differ by 360 degrees are the same). Forces and stress: central differences of this energy.
Scan  right: energy, all forces and the stress tensor agree with the reference. If phi is exactly 180 degrees away from PHI0 the
      energy has its highest point, a cusp; the force there may be that of either side.
MD    right: the conserved quantity changes by less than MD_TOLERANCE in the 4000 steps
"""
import math
import pathlib
import re
import sys
from cases import FORMATS, K, MD_CASES, chain, scan_cases

BOHR, KCAL, BAR = 0.52917720859, 627.5094688, 2.94210107994E8  # Angstrom, kcal/mol, bar in atomic units, as in CP2K
CELL = 15.0/BOHR
ENERGY_TOLERANCE, FORCE_TOLERANCE, STRESS_TOLERANCE = 1.0E-6, 1.0E-5, 1.0E-1  # kcal/mol, kcal/mol/Angstrom, bar
MD_TOLERANCE = 0.1  # kcal/mol
STEP = 1.0E-4  # displacement of the central differences: bohr, and strain


def improper(r):
    def minus(a, b): return [x - y for x, y in zip(a, b)]
    def cross(a, b): return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]
    def dot(a, b): return sum(x*y for x, y in zip(a, b))
    t12, t32, t34 = minus(r[0], r[1]), minus(r[2], r[1]), minus(r[2], r[3])
    m, n = cross(t12, t32), cross(t32, t34)
    return math.atan2(dot(t12, n)*math.sqrt(dot(t32, t32)), dot(m, n))


def smallest_difference(d):
    return math.remainder(d, 2*math.pi)


def reference(name, phi0, phi):
    kind, prefactor, exchanged = FORMATS[name]
    k, zero = prefactor*K, math.radians(-phi0 if exchanged else phi0)
    r = [[x/BOHR for x in atom] for atom in chain(phi)]
    start = smallest_difference(improper(r) - zero)
    sides = [start] if abs(abs(start) - math.pi) > 1E-6 else [math.pi, -math.pi]

    def energy(r, d0):  # d0: difference at the undisplaced positions; keeps the energy on one side of the cusp
        d = d0 + smallest_difference(improper(r) - improper(r_start))
        return k*d**2
    r_start = [list(a) for a in r]
    results = []
    for d0 in sides:
        forces = []
        for a in range(4):
            for x in range(3):
                e = []
                for sign in (1, -1):
                    moved = [list(atom) for atom in r]
                    moved[a][x] += sign*STEP
                    e.append(energy(moved, d0))
                forces.append(-(e[0] - e[1])/(2*STEP)/BOHR)
        stress = []
        for i in range(3):
            for j in range(3):
                e = []
                for sign in (1, -1):
                    moved = [[atom[x] + (sign*STEP*atom[j] if x == i else 0.0) for x in range(3)] for atom in r]
                    e.append(energy(moved, d0))
                stress.append(-(e[0] - e[1])/(2*STEP)/KCAL/CELL**3*BAR)
        results.append((forces, stress))
    return k*start**2, results


def printed(folder):
    if (folder/"exit_code").read_text().strip() != "0":
        return None
    text = (folder/"run.out").read_text()
    energy = float(re.search(r"ENERGY\| Total FORCE_EVAL .*?(-?\d+\.\d+)\s*$", text, re.M).group(1))*KCAL
    forces = [float(x)*KCAL/BOHR for line in re.findall(r"^ FORCES\| +\d+ .*$", text, re.M) for x in line.split()[2:5]]
    part = text[text.index("Analytical stress tensor [bar]"):]
    stress = [float(x) for line in re.findall(r"^ STRESS\| +[xyz] .*$", part, re.M)[1:4] if len(line.split()) == 5 for x in line.split()[2:]]
    if len(stress) != 9:
        stress = [float(x) for line in re.findall(r"^ STRESS\| +[xyz] +-?\d.*$", part, re.M)[:3] for x in line.split()[2:]]
    return energy, forces, stress


def main():
    names = sys.argv[1:]
    right, rows, near_jump = {n: 0 for n in names}, [], {n: [] for n in names}
    changed_outside = []
    for name, phi0, phi in scan_cases():
        e_ref, sides = reference(name, phi0, phi)
        case, cells, all_values = pathlib.Path("scan")/name/f"PHI0_{phi0}"/f"phi_{phi}", [], []
        for n in names:
            values = printed(pathlib.Path(f"results_{n}")/case)
            all_values.append(values)
            if values is None:
                cells.append("run failed")
                continue
            e, f, s = values
            error_f, error_s = min((max(abs(a - b) for a, b in zip(f, fr)), max(abs(a - b) for a, b in zip(s, sr))) for fr, sr in sides)
            ok = abs(e - e_ref) < ENERGY_TOLERANCE and error_f < FORCE_TOLERANCE and error_s < STRESS_TOLERANCE
            right[n] += ok
            cells.append(f"{e:.4f} | {error_f:.1e} | {error_s:.1e} | {'right' if ok else 'WRONG'}")
        zero = -phi0 if FORMATS[name][2] else phi0
        if abs(phi - zero) <= 180 and all_values[0] != all_values[-1]:
            changed_outside.append(str(case))
        rows.append(f"| {name} | {phi0} | {phi} | {e_ref:.4f} | " + " | ".join(cells) + " |")
    header = "| input | PHI0 | phi | energy, reference |" + "".join(f" energy, {n} | largest force error | largest stress error | |" for n in names)
    table = ["# All test cases", "", "Energies in kcal/mol, forces in kcal/mol/Å, stress in bar.", "", header, "|" + "---|"*(4 + 4*len(names))] + rows
    table += ["", "## Molecular dynamics (NVE, 4000 steps of 0.25 fs)", "",
              "Largest change of the conserved quantity with respect to step 0, and the highest temperature.", "",
              "| test case | what it is |" + "".join(f" change, {n} (kcal/mol) | highest temperature (K) | |" for n in names), "|" + "---|"*(2 + 3*len(names))]
    md_right = {n: 0 for n in names}
    for case, text in MD_CASES.items():
        cells = []
        for n in names:
            folder = pathlib.Path(f"results_{n}")/"md"/case
            lines = [l.split() for l in (folder/"run-1.ener").read_text().splitlines() if not l.startswith("#")]
            change = max(abs(float(l[5]) - float(lines[0][5])) for l in lines)*KCAL
            ok = change < MD_TOLERANCE and len(lines) == 4001 and (folder/"exit_code").read_text().strip() == "0"
            md_right[n] += ok
            cells.append(f"{change:.4f} | {max(float(l[3]) for l in lines):.0f} | {'right' if ok else 'WRONG'}")
        table.append(f"| {case} | {text} | " + " | ".join(cells) + " |")
    pathlib.Path("table_all_cases.md").write_text("\n".join(table) + "\n")
    for n in names:
        print(f"{n}: scan {right[n]} of {len(rows)} right, MD {md_right[n]} of {len(MD_CASES)} right")
    print("scan cases with |phi - PHI0| <= 180 whose printed numbers differ between the two builds:", len(changed_outside), changed_outside[:5])
    if len(names) > 1:
        same = [c for c in MD_CASES if len({"\n".join(" ".join(l.split()[:6]) for l in (pathlib.Path(f"results_{n}")/"md"/c/"run-1.ener").read_text().splitlines()[1:])
                                            for n in names}) == 1]
        print("MD cases with identical energies in every step:", same)


if __name__ == "__main__":
    main()

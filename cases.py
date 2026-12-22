"""Test set, fixed before the first run: one improper angle phi between four atoms, energy K*(phi - PHI0)^2 or K/2*(phi - PHI0)^2."""
import math

K = 10.5  # force constant, kcal/mol/rad^2
REFERENCE_ANGLES = [0, 35, 90, 120, 180, -120]  # PHI0, degrees
ANGLES = [-180, -175, -150, -120, -90, -60, -30, -5, 0, 5, 30, 60, 90, 120, 150, 175]  # phi, degrees
FORMATS = {  # name: (KIND in the input section or None for a CHARMM parameter file, prefactor of K, last two atoms exchanged)
    "input_section_CHARMM": ("CHARMM", 1.0, False),
    "input_section_HARMONIC": ("HARMONIC", 0.5, False),
    "input_section_exchanged_atoms": ("CHARMM", 1.0, True),  # &IMPROPER names atoms 1 2 4 3; CP2K then uses -PHI0
    "CHARMM_parameter_file": (None, 1.0, False),
}
CHAIN = ["F", "C", "N", "H"]  # the improper angle is that of the chain F-C-N-H
BOND_LENGTHS, BOND_ANGLES = [1.35, 1.30, 1.02], [115.0, 110.0]  # Angstrom, degrees


def chain(phi):
    """Positions of the chain with the improper angle phi (degrees), C at the origin, moved off the axes by a rotation."""
    (r1, r2, r3), (t1, t2), p = BOND_LENGTHS, [math.radians(t) for t in BOND_ANGLES], math.radians(phi)
    atoms = [(r1*math.sin(t1), 0.0, r1*math.cos(t1)), (0.0, 0.0, 0.0), (0.0, 0.0, r2),
             (r3*math.sin(t2)*math.cos(p), r3*math.sin(t2)*math.sin(p), r2 - r3*math.cos(t2))]
    a, b = 0.7, 0.4
    rotated = []
    for x, y, z in atoms:
        x, y = math.cos(a)*x - math.sin(a)*y, math.sin(a)*x + math.cos(a)*y
        y, z = math.cos(b)*y - math.sin(b)*z, math.sin(b)*y + math.cos(b)*z
        rotated.append((x, y, z))
    return rotated


def scan_cases():
    return [(f, p0, p) for f in FORMATS for p0 in REFERENCE_ANGLES for p in ANGLES]


# molecular dynamics (NVE, 300 K, 4000 steps of 0.25 fs): name and what it is
MD_CASES = {
    "ethylene_CHARMM_file": "C2H4 with the parameter file par_all27_prot_lipid.pot of the CP2K tests (improper HA HA C C, 180 degrees)",
    "CHBrCl_180": "planar CHBrCl, improper Br-C-Cl-H, PHI0 = 180",
    "CHBrCl_0": "the same molecule and force constant, improper C-Br-Cl-H, PHI0 = 0 (never near +-180, control)",
    "chain_0": "F-C-N-H, PHI0 = 0, start at 20", "chain_35": "F-C-N-H, PHI0 = 35, start at 55",
    "chain_90": "F-C-N-H, PHI0 = 90, start at 110", "chain_120": "F-C-N-H, PHI0 = 120, start at 140",
    "chain_180": "F-C-N-H, PHI0 = 180, start at -160", "chain_-120": "F-C-N-H, PHI0 = -120, start at -100",
}

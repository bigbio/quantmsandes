"""Unimod accessions and monoisotopic masses of the modification names andes accepts.

A name is the part of a label such as "GG (K)" before " ("; matching ignores case.
"""

import re

MODS = [
    ("UNIMOD:21", 79.966331, ["Phospho", "Phosphorylation"]),
    ("UNIMOD:1", 42.010565, ["Acetyl", "Acetylation"]),
    ("UNIMOD:121", 114.042927, ["GG", "GlyGly", "Ubiquitinyl"]),
    ("UNIMOD:737", 229.162932, ["TMT6plex", "TMT10plex", "TMT11plex", "TMT"]),
    ("UNIMOD:2016", 304.207146, ["TMTpro", "TMTpro16", "TMTpro18", "TMT16plex", "TMT18plex"]),
    ("UNIMOD:214", 144.102063, ["iTRAQ4plex", "iTRAQ4"]),
    ("UNIMOD:730", 304.205360, ["iTRAQ8plex", "iTRAQ8"]),
    ("UNIMOD:35", 15.994915, ["Oxidation"]),
    ("UNIMOD:4", 57.021464, ["Carbamidomethyl"]),
    ("UNIMOD:7", 0.984016, ["Deamidated", "Deamidation"]),
    ("UNIMOD:28", -17.026549, ["Gln->pyro-Glu"]),
    ("UNIMOD:27", -18.010565, ["Glu->pyro-Glu"]),
    ("UNIMOD:5", 43.005814, ["Carbamyl"]),
]

BY_NAME = {alias.lower(): (accession, mass) for accession, mass, aliases in MODS for alias in aliases}

LABEL = re.compile(r"^\s*(.+?)\s*\(([^()]*)\)\s*$")


def split(label):
    """The (name, where) of a label such as "Phospho (STY)", or None."""
    m = LABEL.match(label)
    return (m.group(1), m.group(2)) if m else None


def resolve(label):
    """The (accession, monoisotopic mass) of a label's modification name, or None when unknown."""
    parts = split(label)
    if parts is None:
        return None
    return BY_NAME.get(parts[0].lower())

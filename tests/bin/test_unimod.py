import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
import unimod  # noqa: E402


@pytest.mark.parametrize("label,accession,mass", [
    ("GG (K)", "UNIMOD:121", 114.042927),
    ("GlyGly (K)", "UNIMOD:121", 114.042927),
    ("Ubiquitinyl (K)", "UNIMOD:121", 114.042927),
    ("phospho (STY)", "UNIMOD:21", 79.966331),
    ("Phosphorylation (STY)", "UNIMOD:21", 79.966331),
    ("TMT10plex (K)", "UNIMOD:737", 229.162932),
    ("TMTpro18 (N-term)", "UNIMOD:2016", 304.207146),
    ("iTRAQ4plex (K)", "UNIMOD:214", 144.102063),
    ("iTRAQ4plex (N-term)", "UNIMOD:214", 144.102063),
    ("iTRAQ8plex (K)", "UNIMOD:730", 304.205360),
    ("Acetylation (Protein N-term)", "UNIMOD:1", 42.010565),
    ("Gln->pyro-Glu (N-term Q)", "UNIMOD:28", -17.026549),
])
def test_aliases_resolve_to_accession_and_mass(label, accession, mass):
    assert unimod.resolve(label) == (accession, mass)


def test_unknown_name_is_none():
    assert unimod.resolve("Methyl (K)") is None
    assert unimod.resolve("no parentheses") is None

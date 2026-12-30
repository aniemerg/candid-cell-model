"""Shared identities for the metabolic calculation, independent of the host."""

from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "calibration/hela/human_gem"
MOLECULES_PER_FMOL = 6.02214076e23 * 1.0e-15
H = 3600.0  # seconds per hour
AA = "ACDEFGHIKLMNPQRSTVWY"
INDEX = {a: i for i, a in enumerate(AA)}
Q, E, L = (INDEX[k] for k in "QEL")

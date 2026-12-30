"""Human NUDT13 (Q86X67) ligand occupancy for RHEA:48868.

UniProtKB 2026_04 lists Mg(2+), Mn(2+).
No direct human measurement is assumed for this association.
Track one Mg(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_nudt13 import nudt13_unloaded, nudt13_retirement, active as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=nudt13_unloaded, active=active, free=ligand,
    association=2 / (U * T), dissociation=0.25 / T,
    loss=nudt13_retirement,
).named("bl_nudt13_ligand")
parts = (activity,)
start = {}

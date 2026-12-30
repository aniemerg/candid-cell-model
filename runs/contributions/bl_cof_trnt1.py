"""Human TRNT1 (Q96Q11) ligand occupancy for RHEA:14433.

UniProtKB 2026_04 lists Mg(2+).
No direct human measurement is assumed for this association.
Track one Mg(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_trnt1 import trnt1_unloaded, trnt1_retirement, active as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=trnt1_unloaded, active=active, free=ligand,
    association=2 / (U * T), dissociation=0.25 / T,
    loss=trnt1_retirement,
).named("bl_trnt1_ligand")
parts = (activity,)
start = {}

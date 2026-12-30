"""Human ACAD10 (Q6JQN1) ligand occupancy for RHEA:86903.

UniProtKB 2026_04 lists FAD.
No direct human measurement is assumed for this association.
Track one FAD per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_acad10 import acad10_unloaded, acad10_retirement, active as active
from runs.contributions.l03_slc25a32 import inside as ligand

activity = LoadSite(
    apo=acad10_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=acad10_retirement,
).named("bl_acad10_ligand")
parts = (activity,)
start = {}

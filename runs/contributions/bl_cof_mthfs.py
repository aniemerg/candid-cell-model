"""Human MTHFS (P49914) ligand occupancy for RHEA:10488.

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
from runs.contributions.l03_matrix_mthfs import mthfs_unloaded, mthfs_retirement, active as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=mthfs_unloaded, active=active, free=ligand,
    association=0.25 / (U * T), dissociation=1 / T,
    loss=mthfs_retirement,
).named("bl_mthfs_ligand")
parts = (activity,)
start = {}

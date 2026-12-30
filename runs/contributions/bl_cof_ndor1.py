"""Human NDOR1 (Q9UHB4) ligand occupancy for RHEA:67716.

UniProtKB 2026_04 lists FAD, FMN.
Cofactor annotation references include PMID 10625700, 23596212.
Track one FAD per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l06_ndor1 import ndor1_unloaded, ndor1_retirement, active as active
from runs.contributions.l03_slc25a32 import outside as ligand

activity = LoadSite(
    apo=ndor1_unloaded, active=active, free=ligand,
    association=0.5 / (U * T), dissociation=0 / T,
    loss=ndor1_retirement,
).named("bl_ndor1_ligand")
parts = (activity,)
start = {}

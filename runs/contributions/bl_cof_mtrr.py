"""Human MTRR (Q9UBK8) ligand occupancy for RHEA:23908.

UniProtKB 2026_04 lists FAD, FMN.
Cofactor annotation references include PMID 17892308.
Track one FAD per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l06_mtrr import mtrr_unloaded, mtrr_retirement, active as active
from runs.contributions.l03_slc25a32 import outside as ligand

activity = LoadSite(
    apo=mtrr_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=mtrr_retirement,
).named("bl_mtrr_ligand")
parts = (activity,)
start = {}

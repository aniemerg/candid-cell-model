"""Human NUDT1 (P36639) ligand occupancy for RHEA:31575.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 15133035.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l11_nudt1 import nudt1_unloaded, nudt1_retirement, enzyme as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=nudt1_unloaded, active=active, free=ligand,
    association=0.5 / (U * T), dissociation=0.25 / T,
    loss=nudt1_retirement,
).named("bl_nudt1_ligand")
parts = (activity,)
start = {}

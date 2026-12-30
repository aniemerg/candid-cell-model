"""Human NUDT10 (Q8NFP7) ligand occupancy for RHEA:32047.

UniProtKB 2026_04 lists Mn(2+).
Cofactor annotation references include PMID 12121577.
Track one Mn(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l10_nudt10 import nudt10_unloaded, nudt10_retirement, active as active
from runs.contributions.l09_tmem165 import mn as ligand

activity = LoadSite(
    apo=nudt10_unloaded, active=active, free=ligand,
    association=2 / (U * T), dissociation=0.1 / T,
    loss=nudt10_retirement,
).named("bl_nudt10_ligand")
parts = (activity,)
start = {}

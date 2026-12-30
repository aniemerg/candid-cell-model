"""Human MAP3K12 (Q12852) ligand occupancy for RHEA:17989.

UniProtKB 2026_04 lists Mg(2+).
No direct human measurement is assumed for this association.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l06_dlk import map3k12_unloaded, map3k12_retirement, dlk as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=map3k12_unloaded, active=active, free=ligand,
    association=0.5 / (U * T), dissociation=0.5 / T,
    loss=map3k12_retirement,
).named("bl_map3k12_ligand")
parts = (activity,)
start = {}

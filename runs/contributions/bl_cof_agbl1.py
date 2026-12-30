"""Human AGBL1 (Q96MI9) ligand occupancy for RHEA:63792.

UniProtKB 2026_04 lists Zn(2+).
No direct human measurement is assumed for this association.
Track one Zn(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l12_agbl1 import agbl1_unloaded, agbl1_retirement, active as active
from runs.contributions.l08_zinc import mobile as ligand

activity = LoadSite(
    apo=agbl1_unloaded, active=active, free=ligand,
    association=0.5 / (U * T), dissociation=0.025 / T,
    loss=agbl1_retirement,
).named("bl_agbl1_ligand")
parts = (activity,)
start = {}

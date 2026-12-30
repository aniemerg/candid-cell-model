"""Human DUS1L (Q6P1R4) ligand occupancy for RHEA:53376.

UniProtKB 2026_04 lists FMN.
No direct human measurement is assumed for this association.
Track one FMN per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l04_dus1l import dus1l_unloaded, dus1l_retirement, active as active
from runs.contributions.l08_riboflavin import fmn as ligand

activity = LoadSite(
    apo=dus1l_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=dus1l_retirement,
).named("bl_dus1l_ligand")
parts = (activity,)
start = {}

"""Human RIMKLA (Q8IXN7) ligand occupancy for RHEA:40035.

UniProtKB 2026_04 lists Mg(2+), Mn(2+).
No direct human measurement is assumed for this association.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l10_rimkla import rimkla_unloaded, rimkla_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=rimkla_unloaded, active=active, free=ligand,
    association=0.5 / (U * T), dissociation=0.1 / T,
    loss=rimkla_retirement,
).named("bl_rimkla_ligand")
parts = (activity,)
start = {}

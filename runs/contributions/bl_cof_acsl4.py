"""Human ACSL4 (O60488) ligand occupancy for RHEA:15421.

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
from runs.contributions.l06_acsl4 import acsl4_unloaded, acsl4_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=acsl4_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.1 / T,
    loss=acsl4_retirement,
).named("bl_acsl4_ligand")
parts = (activity,)
start = {}

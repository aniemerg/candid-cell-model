"""Human CA7 (P43166) ligand occupancy for RHEA:10748.

UniProtKB 2026_04 lists Zn(2+).
No direct human measurement is assumed for this association.
Track one Zn(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l05_ca7 import ca7_unloaded, ca7_retirement, active as active
from runs.contributions.l08_zinc import mobile as ligand

activity = LoadSite(
    apo=ca7_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=ca7_retirement,
).named("bl_ca7_ligand")
parts = (activity,)
start = {}

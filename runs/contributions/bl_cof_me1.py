"""Human ME1 (P48163) ligand occupancy for RHEA:18253.

UniProtKB 2026_04 lists Mg(2+), Mn(2+).
Cofactor annotation references include PMID 7622060, 7757881, 8804575.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l10_me1 import me1_unloaded, me1_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=me1_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.05 / T,
    loss=me1_retirement,
).named("bl_me1_ligand")
parts = (activity,)
start = {}

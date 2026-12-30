"""Human ADPRM (Q3LIE5) ligand occupancy for RHEA:10412.

UniProtKB 2026_04 lists Mn(2+).
Cofactor annotation references include PMID 25692488.
Track one Mn(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l05_adprm import adprm_unloaded, adprm_retirement, active as active
from runs.contributions.l09_tmem165 import mn as ligand

activity = LoadSite(
    apo=adprm_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.05 / T,
    loss=adprm_retirement,
).named("bl_adprm_ligand")
parts = (activity,)
start = {}

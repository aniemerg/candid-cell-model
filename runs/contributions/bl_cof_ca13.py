"""Human CA13 (Q8N1Q1) ligand occupancy for RHEA:10748.

UniProtKB 2026_04 lists Zn(2+).
Cofactor annotation references include PMID 18618712, 40801814.
Track one Zn(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l05_ca13 import ca13_unloaded, ca13_retirement, active as active
from runs.contributions.l08_zinc import mobile as ligand

activity = LoadSite(
    apo=ca13_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.05 / T,
    loss=ca13_retirement,
).named("bl_ca13_ligand")
parts = (activity,)
start = {}

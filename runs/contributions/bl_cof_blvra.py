"""Human BLVRA (P53004) ligand occupancy for RHEA:15797.

UniProtKB 2026_04 lists Zn(2+).
Cofactor annotation references include PMID 8631357.
Track one Zn(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l01_blvra import blvra_unloaded, blvra_retirement, active as active
from runs.contributions.l08_zinc import mobile as ligand

activity = LoadSite(
    apo=blvra_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=blvra_retirement,
).named("bl_blvra_ligand")
parts = (activity,)
start = {}

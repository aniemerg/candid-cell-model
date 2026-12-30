"""Human GAD1 (Q99259) ligand occupancy for RHEA:17785.

UniProtKB 2026_04 lists pyridoxal 5'-phosphate.
Cofactor annotation references include PMID 17384644.
Track one pyridoxal 5'-phosphate per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l05_gad1 import gad1_unloaded, gad1_retirement, gad1 as active
from runs.contributions.l02_pnpo import plp as ligand

activity = LoadSite(
    apo=gad1_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.05 / T,
    loss=gad1_retirement,
).named("bl_gad1_ligand")
parts = (activity,)
start = {}

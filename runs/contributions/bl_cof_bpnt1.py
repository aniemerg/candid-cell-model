"""Human BPNT1 (O95861) ligand occupancy for RHEA:10040.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 10675562.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l12_bpnt1 import bpnt1_unloaded, bpnt1_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=bpnt1_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.05 / T,
    loss=bpnt1_retirement,
).named("bl_bpnt1_ligand")
parts = (activity,)
start = {}

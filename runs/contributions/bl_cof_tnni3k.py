"""Human TNNI3K (Q59H18) ligand occupancy for RHEA:17989.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 12721663.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l06_tnni3k import tnni3k_unloaded, tnni3k_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=tnni3k_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.1 / T,
    loss=tnni3k_retirement,
).named("bl_tnni3k_ligand")
parts = (activity,)
start = {}

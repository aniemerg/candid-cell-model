"""Human TPPP (O94811) ligand occupancy for RHEA:19669.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 21316364.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l12_tppp import tppp_unloaded, tppp_retirement, free as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=tppp_unloaded, active=active, free=ligand,
    association=2 / (U * T), dissociation=0.25 / T,
    loss=tppp_retirement,
).named("bl_tppp_ligand")
parts = (activity,)
start = {}

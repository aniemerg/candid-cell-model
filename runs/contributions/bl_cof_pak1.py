"""Human PAK1 (Q13153) ligand occupancy for RHEA:46608.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 22153498.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l01_bmp_pak import pak1_unloaded, pak1_retirement, pak as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=pak1_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.25 / T,
    loss=pak1_retirement,
).named("bl_pak1_ligand")
parts = (activity,)
start = {}

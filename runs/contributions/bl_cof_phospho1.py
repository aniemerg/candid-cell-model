"""Human PHOSPHO1 (Q8TCT1) ligand occupancy for RHEA:16089.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 15175005.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l10_phospho1 import phospho1_unloaded, phospho1_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=phospho1_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.25 / T,
    loss=phospho1_retirement,
).named("bl_phospho1_ligand")
parts = (activity,)
start = {}

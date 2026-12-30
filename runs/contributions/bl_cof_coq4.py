"""Human COQ4 (Q9Y3A0) ligand occupancy for RHEA:81275.

UniProtKB 2026_04 lists Zn(2+).
Cofactor annotation references include PMID 38295803, 38425362.
Track one Zn(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l10_coq4 import coq4_unloaded, coq4_retirement, coq4 as active
from runs.contributions.l03_slc30a9 import inside as ligand

activity = LoadSite(
    apo=coq4_unloaded, active=active, free=ligand,
    association=0.25 / (U * T), dissociation=0.025 / T,
    loss=coq4_retirement,
).named("bl_coq4_ligand")
parts = (activity,)
start = {}

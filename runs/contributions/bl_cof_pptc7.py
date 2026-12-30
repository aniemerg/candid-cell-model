"""Human PPTC7 (Q8NI37) ligand occupancy for RHEA:20629.

UniProtKB 2026_04 lists Mg(2+), Mn(2+).
Cofactor annotation references include PMID 30267671.
Track one Mg(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_pptc7 import pptc7_unloaded, pptc7_retirement, active as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=pptc7_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.1 / T,
    loss=pptc7_retirement,
).named("bl_pptc7_ligand")
parts = (activity,)
start = {}

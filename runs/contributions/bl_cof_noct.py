"""Human NOCT (Q9UK39) ligand occupancy for RHEA:28050.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 29860338, 30389976.
Track one Mg(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_noct import noct_unloaded, noct_retirement, enzyme as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=noct_unloaded, active=active, free=ligand,
    association=0.25 / (U * T), dissociation=0.5 / T,
    loss=noct_retirement,
).named("bl_noct_ligand")
parts = (activity,)
start = {}

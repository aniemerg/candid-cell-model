"""Human MTG2 (Q9H4K7) ligand occupancy for RHEA:19669.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 34135318.
Track one Mg(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_mtg2 import mtg2_unloaded, mtg2_retirement, factor as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=mtg2_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.05 / T,
    loss=mtg2_retirement,
).named("bl_mtg2_ligand")
parts = (activity,)
start = {}

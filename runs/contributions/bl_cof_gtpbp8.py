"""Human GTPBP8 (Q8N3Z3) ligand occupancy for RHEA:19669.

UniProtKB 2026_04 lists Mg(2+).
No direct human measurement is assumed for this association.
Track one Mg(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_gtpbp8 import gtpbp8_unloaded, gtpbp8_retirement, factor as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=gtpbp8_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.1 / T,
    loss=gtpbp8_retirement,
).named("bl_gtpbp8_ligand")
parts = (activity,)
start = {}

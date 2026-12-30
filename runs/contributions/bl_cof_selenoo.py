"""Human SELENOO (Q9BVL4) ligand occupancy for RHEA:54292.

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
from runs.contributions.l10_selenoo import selenoo_unloaded, selenoo_retirement, enzyme as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=selenoo_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.25 / T,
    loss=selenoo_retirement,
).named("bl_selenoo_ligand")
parts = (activity,)
start = {}

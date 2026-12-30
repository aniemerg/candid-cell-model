"""Human SIRT4 (Q9Y6E7) ligand occupancy for RHEA:63640.

UniProtKB 2026_04 lists Zn(2+).
No direct human measurement is assumed for this association.
Track one Zn(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l05_sirt4 import sirt4_unloaded, sirt4_retirement, enzyme as active
from runs.contributions.l03_slc30a9 import inside as ligand

activity = LoadSite(
    apo=sirt4_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=sirt4_retirement,
).named("bl_sirt4_ligand")
parts = (activity,)
start = {}

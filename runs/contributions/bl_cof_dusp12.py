"""Human DUSP12 (Q9UNI6) ligand occupancy for RHEA:10684.

UniProtKB 2026_04 lists Zn(2+).
No direct human measurement is assumed for this association.
Track one Zn(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l08_dusp12 import dusp12_unloaded, dusp12_retirement, enzyme as active
from runs.contributions.l08_zinc import mobile as ligand

activity = LoadSite(
    apo=dusp12_unloaded, active=active, free=ligand,
    association=2 / (U * T), dissociation=0 / T,
    loss=dusp12_retirement,
).named("bl_dusp12_ligand")
parts = (activity,)
start = {}

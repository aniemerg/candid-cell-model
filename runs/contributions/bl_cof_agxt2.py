"""Human AGXT2 (Q9BYV1) ligand occupancy for RHEA:24248.

UniProtKB 2026_04 lists pyridoxal 5'-phosphate.
No direct human measurement is assumed for this association.
Track one pyridoxal 5'-phosphate per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_agxt2 import agxt2_unloaded, agxt2_retirement, active as active
from runs.contributions.l02_clpx import plp as ligand

activity = LoadSite(
    apo=agxt2_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=agxt2_retirement,
).named("bl_agxt2_ligand")
parts = (activity,)
start = {}

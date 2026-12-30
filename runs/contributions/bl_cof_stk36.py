"""Human STK36 (Q9NRP7) ligand occupancy for RHEA:17989.

UniProtKB 2026_04 lists Mg(2+).
No direct human measurement is assumed for this association.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l02_stk36_gli1 import stk36_unloaded, stk36_retirement, stk36 as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=stk36_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0.25 / T,
    loss=stk36_retirement,
).named("bl_stk36_ligand")
parts = (activity,)
start = {}

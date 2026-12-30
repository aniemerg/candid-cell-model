"""Human PKLR (P30613) ligand occupancy for RHEA:18157.

UniProtKB 2026_04 lists Mg(2+), Mn(2+), K(+).
Cofactor annotation references include PMID 11960989.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l10_pyruvate import pklr_unloaded, pklr_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=pklr_unloaded, active=active, free=ligand,
    association=0.25 / (U * T), dissociation=0.1 / T,
    loss=pklr_retirement,
).named("bl_pklr_ligand")
parts = (activity,)
start = {}

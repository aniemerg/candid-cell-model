"""Human LONP1 (P36776) ligand occupancy for RHEA:13065.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 35870450.
Track one Mg(2+) per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_alas1 import lonp1_unloaded, lonp1_retirement, lon as active
from runs.contributions.l03_pdpr import mg as ligand

activity = LoadSite(
    apo=lonp1_unloaded, active=active, free=ligand,
    association=2 / (U * T), dissociation=0.1 / T,
    loss=lonp1_retirement,
).named("bl_lonp1_ligand")
parts = (activity,)
start = {}

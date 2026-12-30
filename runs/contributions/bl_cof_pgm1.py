"""Human PGM1 (P36871) ligand occupancy for RHEA:23536.

UniProtKB 2026_04 lists Mg(2+).
Cofactor annotation references include PMID 26972339.
Track one Mg(2+) per competent equivalent in cytosol.
Assume the other required groups are available and any alternative ligands absent.
The exchange limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l10_pgm1 import pgm1_unloaded, pgm1_retirement, active as active
from runs.contributions.l07_slc41a1 import mg_in as ligand

activity = LoadSite(
    apo=pgm1_unloaded, active=active, free=ligand,
    association=2 / (U * T), dissociation=0.1 / T,
    loss=pgm1_retirement,
).named("bl_pgm1_ligand")
parts = (activity,)
start = {}

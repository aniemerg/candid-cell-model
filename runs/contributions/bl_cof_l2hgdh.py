"""Human L2HGDH (Q9H9P8) ligand occupancy for RHEA:21252.

UniProtKB 2026_04 lists FAD.
Cofactor annotation references include PMID 16005139.
Track one FAD per competent equivalent in mitochondrial matrix.
Assume the other required groups are available and any alternative ligands absent.
The retained limit and rates are illustrative. Catalysis retains the
group. Protein loss releases it immediately to the common free pool.
See runs.cofactor_exchange for the effective one-site approximation.
"""

from cellmodel import T, U
from runs.cofactor_exchange import LoadSite
from runs.contributions.l03_l2hgdh import l2hgdh_unloaded, l2hgdh_retirement, active as active
from runs.contributions.l03_slc25a32 import inside as ligand

activity = LoadSite(
    apo=l2hgdh_unloaded, active=active, free=ligand,
    association=1 / (U * T), dissociation=0 / T,
    loss=l2hgdh_retirement,
).named("bl_l2hgdh_ligand")
parts = (activity,)
start = {}

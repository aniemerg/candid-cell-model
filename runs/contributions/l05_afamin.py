"""P43652 PMID 26902720. Recombinant Wnt3a formed a soluble
1:1 complex with serum afamin and retained signaling competence.
Wnt3 was also solubilized. Extend this stoichiometry to human pools.
Assume access to NOTUM and receptors resumes after dissociation.
No cleavage or irreversible inactivation on capture. Compare stripped
WNT3A and WNT3-FZD8 occupancy as the same carrier is redistributed.
Count one ligand per occupied afamin including the WNT3A lipid.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l03_porcn import outside
from runs.contributions.l06_wnt3 import outside as wnt3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AfaminCapture(MatrixContact):
    source = (
        "Assume equal encounters 1/(U T) and 2 T residence, as for "
        "RYK-DVL2. Closed extracellular pulse with no mapping from "
        "hepatocyte protein counts or half-lives to secreted carrier."
    )


free, three, three_a = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_afamin", "afamin_wnt3", "afamin_wnt3a",
))
parts: tuple[Component, ...] = (
    AfaminCapture(receptor=free, matrix=wnt3, bound=three).named("afamin_three"),
    AfaminCapture(receptor=free, matrix=outside, bound=three_a).named("afamin_three_a"),
    Access(pool=free).named("afamin_access"),
    Access(pool=wnt3).named("outside_wnt3_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

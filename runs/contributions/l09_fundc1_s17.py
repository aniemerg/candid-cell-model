"""R-HSA-8948146, PMID 24671035. FUNDC1 Ser17 phosphorylation
by ULK1 promotes LC3 binding in the hypoxic cell context. Limit
transfer to the accessible outer-membrane cohort with permissive
inhibitory sites. Add unmarked patches to the l03_fundc1 balance.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_fundc1 import ps17
from runs.contributions.l03_mito_ulk1 import fundc1, local
from runs.contributions.l09_ulk import Initiation
from runs.contributions.l10_exchange import atp_c, adp_c


class Fundc1Marking(Initiation):
    source = (
        "Borrow Beclin priming coefficient 1/(U² T), one ATP per "
        "patch with the phosphate retained through delivery. The "
        "local kinase stays available until l03_mito_ulk1 releases "
        "it. Omit dephosphorylation during this short pulse."
    )


parts: tuple[Component, ...] = (
    Fundc1Marking(kinase=local, site=fundc1, primed=ps17, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}

"""MAR02183 RHEA:44969. PMID 12654921 and R-HSA-8952873
support MECR activity across C6-C16 CoA esters in vitro. Preserve
separate carrier-bound fatty acid synthesis and reuse active MECR.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_long_chain import c14, c14_enoyl
from runs.contributions.l03_mecr_c6 import CoaEnoylReduction, mecr, nadph, nadp
from runs.contributions.l09_turnover import Access


class MyristoylReturn(CoaEnoylReduction):
    source = (
        "Borrow the C6 dilute scale as a ceiling at C14. Default "
        "access zero given uncertain colocalization with the "
        "trifunctional protein substrate. Buffer protons."
    )


route = MyristoylReturn(enzyme=mecr, substrate=c14_enoyl, saturated=c14, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=c14_enoyl).named("matrix_trans_c14_access"),
)
# With fixed C16 delivery compare fraction 0 and 0.1. Every C14
# diverted from HADHA consumes one NADPH and can re-enter either
# VLCAD or LCAD without an intervening loss of acetyl carbon.
start: dict[Stock, Quantity] = {}

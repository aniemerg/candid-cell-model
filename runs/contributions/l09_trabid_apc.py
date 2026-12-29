"""R-HSA-6781905. PMID 18281465 supports APC armadillo-repeat
association with TRABID in 293 cells. Select K63-APC:Axin after
client release, assuming recruitment between CTNNB1 cycles. Use
binding alone given the K29 preference in PMID 25752573. Do not
infer cleavage of the APC chain from an interaction. Follow
HECTD1 editing and recapture of cytosolic CTNNB1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_apc_k63 import pair
from runs.contributions.l09_zranb1 import enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrabidContact(InhibitorBinding):
    source = (
        "Assume one TRABID on one APC:Axin. Borrow unit encounter "
        "1/(U T) and 0.5/T release, masking further CTNNB1 capture "
        "and HECTD1 access only during residence. Retain ubiquitin."
    )


held = cell.stock(cytosol, "trabid_k63_apc_axin", U)
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("trabid_free_access"),
    Access(pool=pair).named("k63_apc_axin_access"),
    TrabidContact(inhibitor=enzyme, partner=pair, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}

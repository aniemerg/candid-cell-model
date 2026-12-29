"""PMID 37725512: EMBOW supports WDR5-KIF2A association in mitosis.
Use the alternate SCRIB product only. Compare free KIF2A shortening
and WDR5 available to WRAD at equal SCRIB message and variable
initiation choice. One EMBOW and WDR5 in both complexes, one KIF2A
at the pole. No direct EMBOW motor catalysis or spindle length output.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_kif2a import active
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_oscrib import oscrib
from runs.contributions.l07_wdr5 import wdr5
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class EmbowContact(SkaPairing):
    source = (
        "Assume rapid nuclear access and subsequent mixing at nuclear "
        "envelope breakdown. Test sequential capture with retention of "
        "EMBOW during pole residence. Assume this local KIF2A cohort "
        "temporarily lacks access to the bulk lattice. Borrow WDR5 "
        "contact 1/(U T) and 2 T dwell. Ignore EMBOW turnover within "
        "this short G2/M window."
    )


pair = cell.stock(nucleus, "embow_wdr5", U)
pole = cell.stock(cytosol, "spindle_embow_wdr5_kif2a", U)
parts: tuple[Component, ...] = (
    EmbowContact(first=oscrib, second=wdr5, pair=pair).named("embow_wdr5_capture"),
    Access(pool=pair).named("embow_wdr5_access"),
    EmbowContact(first=pair, second=active, pair=pole).named("embow_pole_retention"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, pole: 0 * U}

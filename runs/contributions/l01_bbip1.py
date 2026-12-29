"""Replace matched BBS1/8/18 sets with a finite BBIP1 input.

Track the BBS5-bound intermediate and gated BBSome delivery as
BBIP1 varies. Include each encounter, reserved set and downstream
coat in BBS8 and BBS18 totals. BBS1 joins at reservation. The BBS4
contact is completed only at closure in l01_bbs5.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_bbs5 import BbsAddition, sets
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldBinding(SkaPairing):
    source = (
        "PMID 19081074 and doi:10.7554/eLife.53910 human structure, "
        "BBS18 supports BBS8 and BBS4. Choose BBS8 first with 1/(U T) "
        "association and 0.5/T release as in l01_bbs5."
    )


class ScaffoldReservation(BbsAddition):
    source = (
        "Assume one BBS1 reserved per BBS8:BBIP1 before core entry "
        "at 1/(U T), without implying a stable isolated trimer."
    )


one, eight, bbip1, pair = states = tuple(cell.stock(cytosol, name, U) for name in
    ("free_bbs1", "free_bbs8", "free_bbip1", "bbs8_bbip1"))
parts: tuple[Component, ...] = (
    ScaffoldBinding(first=eight, second=bbip1, pair=pair).named("bbip1_scaffoldbinding"),
    Access(pool=pair).named("bbs8_bbip1_access"),
    ScaffoldReservation(precursor=pair, incoming=one, product=sets),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""Conditional apical epithelium. Compare CAMSAP2 Golgi retention and
CTNNA1 recruitment as CAMSAP3 varies. Use p120-positive CDH1:CTNNB1
sites exclusively. Both docked and anchored retain one such site and
one PLEKHA7. Both protected and anchored retain one terminal lattice
unit, one existing minus end and one CAMSAP3. Exclude simultaneous
actin attachment to isolate alternative contacts in a short pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdh1_actin import sites
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_camsap2 import MinusEndCapture, end
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlekhDock(SkaPairing):
    source = (
        "PMID 19041755 PLEKHA7 bridging p120 and Nezha at adherens "
        "junctions. Assume initial 1/(U T) docking and 0.5/T escape."
    )


class ApicalMinusEnd(MinusEndCapture):
    source = (
        "Q9P1Y5 PMIDs 19041755 and 24486153. Replace the Golgi anchor "
        "port by junctional PLEKHA7. Match CAMSAP2 1/(U² T) end capture "
        "and 4 T protection, 1/(U T) tether and 2 T anchored dwell. "
        "Hepatocyte totals and hours do not resolve these rates."
    )


free, adaptor, docked, protected, anchored = states = tuple(cell.stock(cytosol, name, U) for name in
    ("free_camsap3", "free_plekha7", "p120_plekha7", "camsap3_end", "p120_plekha7_camsap3_end"))
parts: tuple[Component, ...] = (
    PlekhDock(first=adaptor, second=sites, pair=docked),
    Access(pool=docked).named("p120_plekha7_access"),
    Access(pool=protected).named("camsap3_end_access"),
    ApicalMinusEnd(end=end, lattice=polymer, factor=free, protected=protected,
                   golgi=docked, anchored=anchored),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

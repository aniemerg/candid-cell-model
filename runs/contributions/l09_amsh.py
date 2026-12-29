"""OmniPath O00238-O95630. PMID 11483516 Figs 5–8 in mammalian
cell assays support indirect MAPK-dependent AMSH phosphorylation
downstream of activated ALK6. Use only the p38-dependent arm with
the terminal kinase unresolved. Transfer SMAD6 sequestration to
the existing ALK2 competition. No direct BMPR1B catalysis or
change to deubiquitinase chemistry inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2o import smad6
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AMSHResponse(Component):
    source = (
        "Assume a single effective mark, persistent over the pulse. "
        "Borrow 1 T unit-input transfer and include any intervening "
        "activation in the coefficient. Restrict to BMP-responsive cells."
    )
    driver: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * driver * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


class Smad6Capture(InhibitorBinding):
    source = (
        "One SMAD6 per cytosolic AMSH. Borrow ALK2 encounter "
        "1/(U T) and 2 T residence. Assume phosphorylation halves "
        "capture with unchanged release. Finite scaffold pulse."
    )


free, marked, held, weak = (
    cell.stock(cytosol, "amsh_" + s, U) for s in ("free", "marked", "smad6", "marked_smad6")
)
parts: tuple[Component, ...] = (
    AMSHResponse(driver=p38, free=free, marked=marked, atp=atp_c, adp=adp_c),
    Access(pool=free).named("free_amsh_access"),
    Smad6Capture(inhibitor=smad6, partner=free, bound=held).named("amsh_smad6"),
    Smad6Capture(inhibitor=smad6, partner=marked, bound=weak,
                 association=0.5 / (U * T)).named("marked_amsh_smad6"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, marked, held, weak)}

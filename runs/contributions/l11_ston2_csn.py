"""Vary competent COP9 with a premodified STON2 pulse and surface
SYT1. Compare sensor recapture and mature NEDD8 availability.
Both tagged and engaged retain a STON2 and NEDD8. Engaged also
retains one COP9. Existing turnover applies to recovered free STON2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_senp8 import mature
from runs.contributions.l11_ston2 import ston
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class StoninRecovery(Component):
    source = (
        "R-HSA-8863723. PMID 21102408 supports CSN4 and torsinA "
        "dependence of stonin stability and SYT1 retrieval. Adopt "
        "Reactome's deneddylation hypothesis, one tag blocking capture "
        "and a competent COPS5-containing signalosome. Condition on "
        "permissive torsinA function, leaving the membrane coupling "
        "unresolved. No direct cytosolic contact with luminal torsin "
        "required. Assume buffered water, 1 T unit encounter and "
        "processing, 2/T access. PMID 35579278 EV2 Tab3 hepatocyte "
        "COPS4 140000 copies/cell does not set neuronal complex U."
    )
    tagged: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * tagged * enzyme,
                 per_cycle=[move(1, tagged, engaged), spend(1, enzyme)])
    process = cycle(rate=turnover * engaged,
                    per_cycle=[move(1, engaged, recovered), form(1, modifier), form(1, enzyme)],
                    publish_extent=True)


tagged = cell.stock(cytosol, "nedd8_ston2", U)
csn = cell.stock(cytosol, "competent_cop9_signalosome", U)
engaged = cell.stock(cytosol, "cop9_nedd8_ston2", U)
parts: tuple[Component, ...] = (
    StoninRecovery(tagged=tagged, enzyme=csn, engaged=engaged, recovered=ston, modifier=mature),
    # Supply now comes from the COPS7B completion of variant 2 in
    # l09_cops7b_csn (CPX-1871), which owns it; the former zero-rate pulse
    # here is removed so there is one owner.
    degradation(csn, 0.05 / T, source="Borrow STON2 free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, csn, engaged)}

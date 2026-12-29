"""TPBG-dependent retention of the shared WNT3A-FZD-LRP6 surface cohort.

With the same secreted WNT3A pulse, supplying TPBG message reduces the
uptake hazard after translation. Surface complexes can dissociate through
l03_lgr6, returning LRP6 to competition with DKK1. Count internal once
in both WNT3A and LRP6 balances. No receptor destruction in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import translation as tr
from runs.contributions.l03_lgr6 import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class WntRetention(Component):
    source = (
        "Q13641 GO:0090090. Dev Cell S1534580711004679, zebrafish Waif1a "
        "association with LRP6 and inhibition of Wnt-induced internalization. "
        "Borrow direction for human TPBG. Assume rapid inhibitory occupancy "
        "with buffered free TPBG, half effect at 1 U. Assume uninhibited "
        "entry matches l03_lgr6 dissociation (0.5/T), and intact recycling "
        "takes 2 T on average. No inference of beta-catenin output."
    )
    inhibitor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    uptake = parameter(0.5 / T, nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(surface, capacity=ceiling * surface, grant=proportional)
    enter = flow(source=surface, target=internal,
                 rate=uptake * surface * (1 * U) / (inhibitor + 1 * U), publish_total=True)
    recycle = flow(source=internal, target=surface, rate=recycling * internal)


message = cell.stock(cytosol, "tpbg_mrna", U)
busy = cell.stock(cytosol, "tpbg_ribosomes", U)
tpbg = cell.stock(cytosol, "surface_tpbg", U)
internal = cell.stock(cytosol, "internal_wnt3a_fzd_lrp6", U)
# Assume immediate delivery of mature inhibitor after translation.
production = tr.Translation(message=message, free=tr.free, engaged=busy, product=tpbg).named("translate_tpbg")
loss = degradation(tpbg, 0.1 / T, source="Assume mean TPBG lifetime of five recycling intervals.")
retention = WntRetention(inhibitor=tpbg, surface=engaged, internal=internal)
parts: tuple[Component, ...] = (production, loss, retention)
start: dict[Stock, Quantity] = {message: 0 * U, busy: 0 * U, tpbg: 0 * U, internal: 0 * U}

"""Optional SR-dependent processing of the remaining CBC-Am fraction.

R-HSA-72103. Use hyperphosphorylated SRSF1 as one representative
enhancer-binding factor (PMC3100968). Assume enhancer availability
on the unprocessed complement of l04_trex_loading's eligible fraction.
Lump splicing and SRSF1 release into productive transfer to TREX,
borrowing splicing-dependent cap-proximal recruitment (PMID 17190602).
Other factors are buffered. No additional transcript or EJC stock.
The enhancer route in l04_srpk3 competes for the same SRSF1. Count
the occupied intermediate toward RNA, CBC and SRSF1 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_srpk3 as sr, l04_trex_loading as trex, l09_srrt as cap
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class PreMessengerAssembly(Component):
    source = "Assume SRRT-like 1 T reversible residence and TREX capture after processing."
    cargo: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recognize = cycle(
        rate=(1 - trex.recruitment.eligible) * capture * cargo * factor,
        per_cycle=[move(1, cargo, bound), spend(1, factor)],
    )
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, cargo), form(1, factor)])
    handoff = cycle(
        rate=trex.recruitment.capture * bound * scaffold,
        per_cycle=[move(1, bound, loaded), spend(1, scaffold), form(1, factor)],
        publish_extent=True,
    )


bound = cell.stock(nucleus, "srsf1_cbc_am_pre_mrnp", U)
parts: tuple[Component, ...] = (
    Access(pool=sr.ready).named("hyperphosphorylated_srsf1_access"),
    Access(pool=bound).named("srsf1_pre_mrnp_access"),
    PreMessengerAssembly(cargo=cap.bound, factor=sr.ready, bound=bound,
                         scaffold=trex.free, loaded=trex.bound),
)
start: dict[Stock, Quantity] = {bound: 0 * U}

"""An alternative to preloaded MPP10 sets. Count the same nuclear
RPS5 and MPP10 trimer across direct and assisted assembly. A completed
handoff enters RPS23 selection, retaining one 47S and one uS7.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_rps5 import imported, waiting, pre_rrna
from runs.contributions.l06_mpp10 import trimer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class HeadDelivery(Component):
    source = (
        "PMID 28813493 fungal Mpp10-Rps5 association, dispensable in "
        "yeast growth assays. PMID 34516797 human processome context. "
        "Test a facultative delivery route with reversible loading onto "
        "the free trimer. No obligatory chaperone or affinity gain. "
        "Borrow RPS5 insertion 4/(U T), RNA capture 2/(U T), assume "
        "1/T dissociation and retention of the trimer in recycling sets."
    )
    module: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    insertion = parameter(4 / (U * T), nonnegative=True)
    association = parameter(2 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=association * sets * precursor,
                    per_cycle=[move(1, sets, pending), spend(1, precursor)])
    bind = cycle(rate=insertion * module * protein,
                 per_cycle=[move(1, module, loaded), spend(1, protein)])
    release = cycle(rate=off * loaded, per_cycle=[move(1, loaded, module), form(1, protein)])
    deliver = cycle(rate=insertion * loaded * pending,
                    per_cycle=[move(1, pending, product), spend(1, loaded)], publish_extent=True)


loaded, partial, pending = (
    cell.stock(nucleus, name, U) for name in (
        "mpp10_imp3_imp4_us7", "ssu_without_mpp10_module_us7_us12", "47s_waiting_mpp10_us7_us12",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=imported).named("nuclear_rps5_access"),
    Access(pool=trimer).named("mpp10_module_access"),
    Access(pool=loaded).named("mpp10_us7_access"),
    HeadDelivery(module=trimer, protein=imported, loaded=loaded, sets=partial,
                 precursor=pre_rrna, pending=pending, product=waiting),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, partial, pending)}

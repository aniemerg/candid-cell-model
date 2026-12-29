"""FCHO1 recruitment of the exchangeable EPS15 cohort.

P42566, PMID 12807910 supports coat assembly, PMC4731787 discusses
FCHO1/2 binding to EPS15 during AP2 recruitment. Assume one competent
FCHO1 interface retains one mobile adaptor equivalent at a nascent pit.
Resolve only early occupancy. Assume EPS15 returns to the exchangeable
pool before dynamin-dependent cadherin entry or endosomal SPOPL tagging.
No direct cadherin contact inferred from the interaction screen.

At fixed EPS15 compare SPOPL turnover and later CDH1 entry with
different FCHO1 supply. Count bound once in each partner balance.
Retain the existing protein loss pathway. Hepatocyte protein half-life
does not set the pit residence time.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_spopl import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyPit(Component):
    source = (
        "Treat membrane-localized FCHO1 as a short fixed cohort. "
        "Borrow EPN3 unit-input capture and 2 T residence. Share "
        "mobile adaptor with SPOPL at two uses per T."
    )
    scaffold: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * scaffold * mobile,
                 per_cycle=[move(1, mobile, bound), spend(1, scaffold)], publish_extent=True)
    return_mobile = cycle(rate=release * bound,
                          per_cycle=[move(1, bound, mobile), form(1, scaffold)])


scaffold = cell.stock(cytosol, "surface_fcho1_sites", U)
bound = cell.stock(cytosol, "early_pit_fcho1_eps15", U)
parts: tuple[Component, ...] = (EarlyPit(scaffold=scaffold, mobile=client, bound=bound),)
start: dict[Stock, Quantity] = {scaffold: 0 * U, bound: 0 * U}

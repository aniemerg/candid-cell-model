"""A2RUS2. PMID 25925668 and PMC4614915 report 14-3-3
association with phosphorylated DENND3. Interpret l11_dennd3
S554/S572 as study numbering, corresponding to S472/S490 in
the human UniProt entry. Keep the existing double mark. One
shared YWHAZ dimer proxies a 14-3-3 binding unit. Test the
hypothesis that retention delays phosphate loss while preserving
GEF activity. Compare TFRC delivery and CDC25C access to YWHAZ.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l05_mitf_ywha import AdapterBinding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dennd3 import active, inactive, marked, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetainedExchange(Component):
    source = (
        "Use the l11_dennd3 1 T unit-input exchange for bound "
        "GEF. Each exchange returns one GDP and binds one GTP. "
        "Reuse the existing Rab12 hydrolysis step. Count two "
        "phosphates and one DENND3 in each held complex."
    )
    held: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=exchange * held * before * donor,
                 per_cycle=[move(1, before, after), move(1, donor, displaced)], publish_extent=True)


held = cell.stock(cytosol, "bisphospho_dennd3_ywhaz", U)
parts: tuple[Component, ...] = (
    AdapterBinding(factor=marked, vacant=ywhaz, bound=held).named("dennd3_ywhaz"),
    RetainedExchange(held=held, before=inactive, after=active, donor=gtp, displaced=gdp),
    Access(pool=marked).named("dennd3_marked_access"),
    Access(pool=inactive).named("rab12_gdp_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

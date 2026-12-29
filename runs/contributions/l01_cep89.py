"""PMID 39882855, CEP89-dependent NCS1 localization and
myristoylation-dependent vesicle recruitment. Use CEP89-containing
appendages from l12_c2cd3. At fixed vesicles compare IFT-A loading
with or without mature NCS1. Each occupied site retains its existing
CEP89 and one NCS1. Docking consumes one vesicle and one site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_cep83 import assembled, vesicles, docked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NcsCapture(Component):
    source = (
        "Assume one NCS1 per effective CEP89 contact. Borrow 1 T unit "
        "capture and 2 T residence. Test twice the basal vesicle "
        "encounter rate when occupied, matching TTBK2 priming scale. "
        "Permit adaptor reuse after docking. Retain independent basal "
        "capture and assume alternate routes use vacant sites."
    )
    adaptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    docking = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * site * adaptor,
                 per_cycle=[move(1, site, occupied), spend(1, adaptor)])
    leave = cycle(rate=off * occupied, per_cycle=[move(1, occupied, site), form(1, adaptor)])
    dock = cycle(rate=docking * occupied * vesicle,
                 per_cycle=[move(1, occupied, attached), spend(1, vesicle), form(1, adaptor)],
                 publish_extent=True)


adaptor = cell.stock(cytosol, "myristoylated_ncs1", U)
occupied = cell.stock(cytosol, "appendage_cep89_ncs1", U)
parts: tuple[Component, ...] = (
    NcsCapture(adaptor=adaptor, site=assembled, occupied=occupied, vesicle=vesicles, attached=docked),
    Access(pool=occupied).named("cep89_ncs1_access"),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, occupied: 0 * U}

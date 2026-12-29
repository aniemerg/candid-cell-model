"""O95967. Is secretory fibulin-4 limiting before pro-LOX cleavage?

PMID 33239290 mammalian evidence links fibulin-4 in the trans-Golgi
network to ATP7A-dependent copper transfer and LTQ formation. Use a
separate apo-pro-LOX pulse requiring explicit presentation instead of
the efficient background of l01_atp7a_lox. Do not seed both routes for
one precursor. Keep copper transport and ATP costs in l07_dbh. Assume
rapid subsequent cofactor chemistry with oxygen buffered, no cleavage
until secretion. Send EFEMP2 onward to the l02_restin matrix cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_restin import free
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l07_dbh import delivered
from runs.contributions.l09_bmp1 import precursor


class ProloxPresentation(Component):
    source = (
        "Assume 1:1 binding on a 1 T unit encounter scale and committed "
        "delivery, one copper per complex at the l01_atp7a_lox scale. "
        "Assume 2 T secretion and dissociation on arrival. Neither "
        "ATP7A residence nor obligatory co-secretion inferred."
    )
    scaffold: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    copper: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * scaffold * apo, per_cycle=[move(1, apo, bound), spend(1, scaffold)])
    load = cycle(rate=transfer * bound * copper, per_cycle=[move(1, bound, loaded), spend(1, copper)],
                 publish_extent=True)
    release = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, secreted), form(1, external)], publish_extent=True)


scaffold, apo, bound, loaded = states = tuple(golgi_stock(name) for name in (
    "efemp2", "prolox_pending_efemp2", "efemp2_apo_prolox", "efemp2_cu_prolox",
))
parts: tuple[Component, ...] = (
    ProloxPresentation(scaffold=scaffold, apo=apo, bound=bound, copper=delivered,
                       loaded=loaded, secreted=precursor, external=free),
)
# Compare competition for DBH metalation and BMP1 cleavage across
# scaffold pulses. Count loaded in copper totals, both complexes
# in pro-LOX and EFEMP2 totals before release.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

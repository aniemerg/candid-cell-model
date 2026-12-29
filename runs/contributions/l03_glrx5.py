"""Q86SX6. PMID 30137089 and CPX-6863 for a 1:1
BOLA3:GLRX5 carrier. Model two GLRX5 per independent cluster
carrier in l03_ndufs8. Reserve chain equivalents before
loading without assuming an isolated stable apo homodimer.
Glutathione remains buffered in both transfer mechanisms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l01_bola3 import empty
from runs.contributions.l03_ndufs8 import carrier
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GlutaredoxinAllocation(Component):
    source = (
        "Match one chain/T commitment on each branch at unit "
        "free inputs. Keep allocation over repeated cluster "
        "transfers during the pulse. No measured rate preference."
    )
    single: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    hetero: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=assembly * single * partner,
                    per_cycle=[spend(1, single), spend(1, partner), form(1, hetero)], publish_extent=True)
    reserve = cycle(rate=0.5 * assembly * single * single,
                    per_cycle=[spend(2, single), form(1, paired)], publish_extent=True)


message, engaged, precursor = (
    cell.stock(cytosol, "glrx5_" + label, U) for label in ("mrna", "ribosomes", "precursor")
)
single = cell.stock(matrix, "unpaired_glrx5", U)
partner = cell.stock(matrix, "unpaired_bola3", U)
# PMID 29449567 Data 2 row 1803. Borrow mean whole hepatocyte
# half-life (125.736 and 129.029 h) at illustrative 10 min/T.
loss = 0.693147 / (127.3825 * 6 * T)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("glrx5", precursor, single)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_glrx5"),
    GlutaredoxinAllocation(single=single, partner=partner, hetero=empty, paired=carrier),
    Access(pool=single).named("glrx5_partner_access"),
    degradation(single, loss, source="Use total protein loss as unpaired proxy."),
)
# Compare N2 loading and mtSSU maturation at matched chain
# supply as BOLA3 varies. Count one GLRX5 per heterocomplex
# and two per reserved pair, including loaded carriers.
start.update({s: 0 * U for s in (message, engaged, precursor, single, partner)})

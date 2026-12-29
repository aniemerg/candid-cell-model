"""PMID 23260140, R-HSA-9865412. Human TIMM21 links imported
COX4 to MITRAC. Resolve a channelled cohort where TIMM21 remains
associated with the SORT unit during transfer to COA3:COX14:COX1.
This timing is assumed. No isolated COA3:TIMM21 dimer inferred.
Keep ordinary lateral insertion available when MITRAC is absent.

At fixed processed COX4 vary COA3 and compare inserted COX4
available to YME1L1 and subsequent COX1 module production.
One transfer complex holds one SORT slot, processed COX4, COX1
and one COA3:COX14 pair. Existing l02_cmc1 allocates early MITRAC.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cox14 import held, paired
from runs.contributions.l03_timm23_sort import processed, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MitracChannel(Component):
    source = (
        "Assume 1 T unit encounter competing equally with SORT exit "
        "and 1 T committed delivery as for lateral release."
    )
    source_slot: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    couple = cycle(rate=capture * source_slot * acceptor,
                   per_cycle=[move(1, acceptor, bridge), spend(1, source_slot)])
    insert = cycle(rate=delivery * bridge,
                   per_cycle=[move(1, bridge, product), form(1, slot)], publish_extent=True)


bridge = cell.stock(matrix, "timm21_sort_cox4i1_mitrac_coa3_cox14_co1", U)
parts: tuple[Component, ...] = (
    Access(pool=processed).named("processed_cox4i1_access"),
    MitracChannel(source_slot=processed, acceptor=held, bridge=bridge, product=paired, slot=free),
)
start: dict[Stock, Quantity] = {bridge: 0 * U}

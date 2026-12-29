"""Couple eS10 methyl transfer to late 40S supply.

P46783 PMID 20159986 identifies PRMT5-dependent RPS10 Arg158
and Arg160 methylation and supports an assembly role. Resolve
two transfers at each site as an illustrative symmetric dimethyl
endpoint. Assume ordered transfers, rapid adaptor exchange of the
existing cytosolic PRMT5 pool and rapid nuclear import on assembly.
Allow unmethylated incorporation at half speed, a sensitivity assumption
without assigning the measured variant phenotype to unmarked protein.

At matched RPS10, NOB1-PNO1 sets and pre-40S vary SAM supply with
the implicit eS10 export rate in RIOK1 off. Compare RPS26 use and
competition with SmD1. Count one SAH per transfer, one eS10 and one
set per exported particle, retaining only eS10 after cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_prmt5 as prmt, l05_riok1 as rio
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Es10Entry(Component):
    source = "Assume 1 T at unit marked protein and sets as for RIOK1 export."
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    _base = loading * precursor * sets
    slow = cycle(rate=0.5 * _base * plain,
                 per_cycle=[move(1, precursor, late), spend(1, sets), spend(1, plain)], publish_extent=True)
    fast = cycle(rate=_base * marked,
                 per_cycle=[move(1, precursor, late), spend(1, sets), spend(1, marked)], publish_extent=True)


forms = tuple(cell.stock(cytosol, "rps10_methyl_count_" + str(i), U) for i in range(5))
parts: tuple[Component, ...] = (
    *(prmt.SmTransfer(enzyme=prmt.enzyme, donor=prmt.pool.sam, spent=prmt.pool.sah,
                      substrate=forms[i], product=forms[i+1]).named("rps10_transfer_" + str(i))
      for i in range(4)),
    Es10Entry(plain=forms[0], marked=forms[-1], precursor=rio.immature, sets=rio.sets, late=rio.late),
    Access(pool=rio.sets).named("nob1_pno1_access"),
    Access(pool=forms[0]).named("rps10_access"),
    synthesis(forms[0], 0 * U / T, source="Optional new eS10."),
    degradation(forms[0], 0.1 / T, source="Assume 10 T lifetime for free unmodified eS10."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in forms}

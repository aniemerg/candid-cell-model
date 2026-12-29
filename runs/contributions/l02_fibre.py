"""R-HSA-2213201. Type I fibril apposition during fibre assembly.

PMID 22122012 equine tendon decorin and dermatan sulfate alignment
motivates an illustrative human tendon scenario with one processed
decorin per accessible mature type I patch. Count encounters between
two decorated patches on different fibrils, conditional on alignment.
This is a local contact count. No fixed fibril size, new covalent
linkage or obligatory decorin requirement for whole fibres inferred.
Assume DS already carried by each selected extracellular decorin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_dcn import DecorinRetention, dcn
from runs.contributions.l02_hlpyr import mature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrilApposition(Component):
    source = (
        "Choose 0.5/(U T) including pair symmetry, matching decorin "
        "capture per site at unit input. Use 4 T contact residence "
        "and two pools/T allocation as for other decorin partners."
    )
    coated: Stock = reads_amount(U)
    aligned: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(coated, capacity=limit * coated, grant=proportional)
    assemble = cycle(rate=capture * coated * coated,
                     per_cycle=[spend(2, coated), form(1, aligned)], publish_extent=True)
    separate = cycle(rate=off * aligned, per_cycle=[spend(1, aligned), form(2, coated)])


coated = cell.stock(cytosol, "matrix_decorin_collagen_i_patch", U)
aligned = cell.stock(cytosol, "matrix_decorin_collagen_i_apposition", U)
parts: tuple[Component, ...] = (
    DecorinRetention(core=dcn, partner=mature, bound=coated).named("decorin_i"),
    FibrilApposition(coated=coated, aligned=aligned),
)
# Compare XII occupancy and decorin availability to VI with and
# without apposition. Count coated + 2 aligned in both decorin
# and pyridinoline totals. l02_facit shares mature patches.
start: dict[Stock, Quantity] = {coated: 0 * U, aligned: 0 * U}

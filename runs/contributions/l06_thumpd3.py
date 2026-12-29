"""Compare SAM supply versus TRMT112-bound THUMPD3 availability.
One bound precursor holds one tRNA-Gly and one heterodimer. Both marked
and unmarked exits feed GARS1 and the existing glycine delivery route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_glytrna import free
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycineMaturation(Component):
    source = (
        "Q9BV44 RHEA:51116, PMID 34669960 Fig 6 supports human cytosolic "
        "tRNA-Gly substrates. Follow an additional eligible cohort at "
        "G6 only. Count assembled THUMPD3-TRMT112 and assume one encounter "
        "per carrier, 1 T residence without donor, 1/T transfer at 4 U "
        "nucleocytosolic SAM and 2/T access. Assume equal subsequent "
        "charging, no catalytic requirement for export or GARS1 binding."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    enzymes = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    outcomes = share(bound, capacity=ceiling * bound, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * precursor * enzyme,
                    per_cycle=[move(1, precursor, bound), spend(1, enzyme)])
    bypass = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, mature), form(1, enzyme)], publish_extent=True)
    methylate = cycle(rate=transfer * bound * donor,
                      per_cycle=[move(1, bound, mature), form(1, enzyme), move(1, donor, spent)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_thumpd3_trmt112", U)
precursor = cell.stock(cytosol, "trna_gly_before_g6_visit", U)
bound = cell.stock(cytosol, "thumpd3_trmt112_trna_gly", U)
processing = GlycineMaturation(enzyme=active, precursor=precursor, bound=bound,
                              mature=free, donor=sam, spent=sah)
supply = synthesis(active, 0.1 * U / T, source="Assume 1 U idle complex abundance.")
loss = degradation(active, 0.1 / T, source="Assume free complex lifetime 10 T.")
parts: tuple[Component, ...] = (processing, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, bound: 0 * U}

"""Conditional extracellular carrier pulse. Compare IGF1R activation
and IRS1 marking at matched SYT10 release with varying IGFBP5 and ALS.
Include both complexes in ligand and carrier totals and only ternary
in bound ALS. Index external stocks like l11_syt10. Supply ALS only
for a compartment with circulating carrier access.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IgfCarrier(Component):
    source = (
        "P24593, PMID 9497324 human IGF-loaded IGFBP5 forms a ternary "
        "complex with ALS. Assume 1:1:1 assembly with IGF1 first, "
        "receptor access only after dissociation. Borrow l06_igf1r "
        "1 T binding at unit partners. Assume carrier residence twice "
        "the preactivation receptor dwell and 2 T ALS residence. "
        "No clearance or extracellular proteolysis in this pulse."
    )
    ligand: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    als: Stock = reads_amount(U)
    binary: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    partition = share(binary, capacity=ceiling * binary, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    unloading = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * ligand * carrier,
                 per_cycle=[move(1, carrier, binary), spend(1, ligand)], publish_extent=True)
    free = cycle(rate=release * binary, per_cycle=[move(1, binary, carrier), form(1, ligand)])
    join = cycle(rate=loading * binary * als,
                 per_cycle=[move(1, binary, ternary), spend(1, als)], publish_extent=True)
    split = cycle(rate=unloading * ternary, per_cycle=[move(1, ternary, binary), form(1, als)])


carrier, als, binary, ternary = (
    cell.stock(cytosol, name, U) for name in (
        "outside_igfbp5", "outside_igfals", "outside_igf1_igfbp5", "outside_igf1_igfbp5_als",
    )
)
parts: tuple[Component, ...] = (
    IgfCarrier(ligand=released, carrier=carrier, als=als, binary=binary, ternary=ternary),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, als, binary, ternary)}

parts = (*parts, *shared_draws(ternary))

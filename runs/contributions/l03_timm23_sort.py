"""Reactome R-HSA-1299487 and R-HSA-1299482 infer lateral sorting
from yeast TIM23. PMID 23260140 and R-HSA-9865412 support human
TIMM21-dependent connection of COX4 to MITRAC. Apply the inferred
sorting route to COX4I1. This additional pulse does not replace the
ongoing supply of complete sets in l10_complex_iv.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_complex_iv import precursor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SortEntry(Component):
    source = (
        "Track IMS-facing cargo and inner membrane under matrix. "
        "Assume one COX4I1 per preassembled SORT slot, separate from "
        "the PAM pool, with permissive potential. Lump cleavage and "
        "lateral release. Assume one T each for unit-input capture, "
        "insertion and handoff, faster than 5 T PET100 maturation."
    )
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * cargo * free,
                    per_cycle=[spend(1, cargo), spend(1, free), form(1, bound)])
    lateral = cycle(rate=release * bound,
                    per_cycle=[spend(1, bound), form(1, inserted), form(1, free)])
    match = cycle(rate=completion * inserted * partners,
                  per_cycle=[spend(1, inserted), spend(1, partners), form(1, matched)],
                  publish_extent=True)


free, cargo, bound, inserted, partners = (
    cell.stock(matrix, name, U) for name in (
        "free_timm23_sort", "ims_cox4i1", "timm23_sort_cox4i1",
        "inner_membrane_cox4i1", "complex_iv_sets_lacking_cox4i1",
    )
)
route = SortEntry(free=free, cargo=cargo, bound=bound, inserted=inserted,
                  partners=partners, matched=precursor)
parts: tuple[Component, ...] = (route,)
# Supply equal precursor and complementary sets. Compare PET100 flux
# with free slots reduced. Sum cargo, bound, inserted and cumulative
# matching for COX4. Free + bound counts the closed translocase pool.
start: dict[Stock, Quantity] = {free: 1 * U, cargo: 0 * U, bound: 0 * U, inserted: 0 * U, partners: 0 * U}

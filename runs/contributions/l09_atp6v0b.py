"""Q99437 and PMID 33065002. Count one c-double-prime per
human V0 and nine subsequent c positions in l09_atp6v0c.
doi:10.1002/hep.31218 supports VMA21-dependent V0 assembly in
human fibroblasts. Use a finite ER chaperone pass, with no claim
of direct selective binding to c-double-prime. Follow recycling
endosome proton recovery and secondary chloride uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_atp6v0a1 import rest
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VzeroInitiation(Component):
    source = (
        "Reserve one VMA21 per committed sector equivalent at the "
        "first resolved step. Pool remaining machinery including d1 "
        "as one kit. Assume 1 T capture at unit partners and effective "
        "2 T residence including chaperone recycling. Release hands off "
        "the kit for a1 loading. No physical assembly order inferred."
    )
    subunit: Stock = reads_amount(U)
    kit: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * subunit * kit * helper,
                    per_cycle=[move(1, subunit, held), spend(1, kit), spend(1, helper)])
    return_helper = cycle(rate=release * held,
                          per_cycle=[move(1, held, primed), form(1, helper)], publish_extent=True)


subunit, kit, helper, held = (
    cell.stock(cytosol, name, U) for name in (
        "er_atp6v0b", "er_v0_d1_partner_sets", "er_vma21", "vma21_v0b_partner_sets",
    )
)
parts: tuple[Component, ...] = (
    VzeroInitiation(subunit=subunit, kit=kit, helper=helper, held=held, primed=rest),
    *(component for s, label in ((subunit, "atp6v0b"), (helper, "vma21")) for component in (
        Access(pool=s).named(label + "_access"),
        synthesis(s, 0 * U / T, source="Optional ER-accessible cohort."),
        degradation(s, 0.1 / T, source="Borrow 10 T free ATP6V0C lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (subunit, kit, helper, held)}

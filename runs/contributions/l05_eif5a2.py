"""P13639 and PMID 27115996, structural evidence for mutually exclusive
ribosome occupancy by eIF5A and eEF2. PMC5499558 supports a broader
elongation role beyond polyproline. Test a conditional hypusinated
Q9GZV4 cohort with an eIF5A-sensitive preceding context, without
asserting isoform specificity or dependence on terminal Phe.

Each complex retains one 80S and the same Phe tRNA. Release eIF5A2
after peptide transfer before l05_phe_delivery recruits eEF2.
Compare the two translocation extents and Ile completion against
factor input. Include the assisted extent in total peptide transfers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_phe_delivery import states
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AssistedPeptideTransfer(Component):
    source = (
        "Borrow the 1/T unit eIF5A assistance scale of l06_eif5a for "
        "recruitment. Assume a 0.5 T assisted transfer dwell compared "
        "with 1 T for spontaneous transfer. Retain both alternatives."
    )
    accepted: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(2 / T, nonnegative=True)
    capture = cycle(rate=binding * accepted * factor,
                    per_cycle=[move(1, accepted, occupied), spend(1, factor)])
    assist = cycle(rate=transfer * occupied,
                   per_cycle=[move(1, occupied, ready), form(1, factor)], publish_extent=True)


factor = cell.stock(cytosol, "hypusinated_eif5a2", U)
occupied = {k: cell.stock(cytosol, f"eif5a2_phe_{k}_80s", U) for k in states}
parts: tuple[Component, ...] = (
    synthesis(factor, 0 * U / T, source="Conditional supply of the mature second isoform."),
    degradation(factor, 0.05 / T, source="Borrow eIF5A free 20 T lifetime."),
    Access(pool=factor).named("eif5a2_access"),
    *(part for k, group in states.items() for part in (
        Access(pool=group["accommodated"]).named("phe_acceptor_access_" + k),
        AssistedPeptideTransfer(accepted=group["accommodated"], factor=factor,
                                occupied=occupied[k], ready=group["translocating"]
                                ).named("assist_phe_" + k),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, *occupied.values())}

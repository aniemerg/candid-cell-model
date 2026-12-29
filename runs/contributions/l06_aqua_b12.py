"""Optional typed B12 and preexisting apo-MTR pulse. Preserve
untyped ABCD4 cargo separately. Compare methionine output at equal
SAM with or without this apo cohort. Two one-electron reductions
per NADPH, followed by the separate MTRR reductive methylation.
Include the preexisting holo-MTR source and loss in MTR totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l06_mtrr import active, inactive, nadph, nadp, parts as mtrr_parts
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


recovery = mtrr_parts[0]


class AquaReduction(Component):
    source = (
        "MAR08613 Q9UBK8 RHEA:20754 PMID 16769880 human reductase "
        "and apo synthase reconstitution. Treat transfer as effective "
        "capture including unresolved chaperones, 1/(U T) matching "
        "MMACHC capture. Allocate only the fraction outside inactive "
        "MTR occupancy at the same 1 U client scale. Borrow donor "
        "Km scale and paired turnover. Buffer water and proton."
    )
    enzyme: Stock = reads_amount(U)
    aqua: Stock = reads_amount(U)
    cob: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capture = parameter(1/(U*T), nonnegative=True)
    _available = enzyme * (1*U) / (1*U + loaded)
    reduce = cycle(rate=recovery.turnover * _available * aqua / (1*U + aqua)
                   * donor / (recovery.half + donor),
                   per_cycle=[move(2, aqua, cob), move(1, donor, spent)], publish_extent=True)
    load = cycle(rate=capture * apo * cob,
                 per_cycle=[move(1, apo, loaded), spend(1, cob)], publish_extent=True)


aqua, cob, apo = (cell.stock(cytosol, name, U) for name in (
    "aquacobalamin", "cob_ii_alamin", "apo_mtr",
))
parts: tuple[Component, ...] = (
    AquaReduction(enzyme=active, aqua=aqua, cob=cob, apo=apo, loaded=inactive, donor=nadph, spent=nadp),
)
start: dict[Stock, Quantity] = {aqua: 0 * U, cob: 0 * U, apo: 0 * U}

"""Q9Y2I9, PMID 17646400 Rab8a GAP specificity and ciliary context.
Compare PKD2 delivery and cenexin occupancy across membrane TBC1D30
pulses at fixed Rabin8. The existing 0.25/T reset represents background
excluding this added cohort. Count a retained GDP and released Pi per
extra GTP hydrolysis. Do not return free GDP until exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_rabin8 import active, resting
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TbcThirtyReset(Component):
    source = (
        "Assume access to unoccupied membrane Rab8A only. Borrow the "
        "EPI64 1/T hazard at 1 U active GAP in the dilute limit, without "
        "requiring JFC1 binding. Water and protons buffered."
    )
    gap: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * gap * loaded,
                      per_cycle=[move(1, loaded, reset), form(1, pi)], publish_extent=True)


gap = cell.stock(cytosol, "membrane_active_tbc1d30", U)
parts: tuple[Component, ...] = (
    TbcThirtyReset(gap=gap, loaded=active, reset=resting, pi=phosphate_c),
    synthesis(gap, 0 * U / T, source="Optional membrane active GAP supply."),
    degradation(gap, 0.1 / T, source="Borrow Rabin8 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {gap: 0 * U}

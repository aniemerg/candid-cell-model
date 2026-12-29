"""A neuronal precursor pulse can compete with U3 for NOP58.
Count recruited NOP58 in active particles through retirement. GAP43
processing reads assembled enzyme and draws on shared SAM.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_fbll1 import active
from runs.contributions.l10_nop58 import nop58
from runs.nuclear_inventory import cell, nucleus


class NeuronalBoxCD(Component):
    source = (
        "A6NHQ2/Q9Y2X3 and PMID 39570315, neuronal FBLL1 snoRNP and "
        "GAP43 methylation. CPX-26377 inferred assembly as in l04_fbll1. "
        "Assume a closed cohort containing two FBLL1, guide and all "
        "other partners except one final NOP58. Borrow basal U3 capture "
        "1/(U T). No SUMO preference assumed. Existing particle loss "
        "retires the complete set without recycling free subunits."
    )
    partial: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=binding * partial * partner,
                   per_cycle=[move(1, partial, assembled), spend(1, partner)], publish_extent=True)


partial = cell.stock(nucleus, "neuronal_fbll1_sets_missing_one_nop58", U)
parts: tuple[Component, ...] = (NeuronalBoxCD(partial=partial, partner=nop58, assembled=active),)
start: dict[Stock, Quantity] = {partial: 0 * U}

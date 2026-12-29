"""P12883. Treat existing ventricular heads as MYH7. PMC6126717
supports slow-turnover states in human beta-cardiac myosin. PMID
31142654 links cardiac MyBP-C phosphorylation to that population
in mouse myocardium. Model a reversible MyBP-C-supported fraction,
distinct from the MYL3 pause after thin filament engagement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import heads
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RestingPairs(Component):
    source = (
        "Assume one effective dephosphorylated MyBP-C contact for two "
        "heads on the same preformed molecule. Use half the available "
        "head count as pair opportunities. Assume 1 T encounter at "
        "unit contact and 2 T mean rest. Withhold paired heads from "
        "the existing actin-activated cycle. Basal ATPase of both "
        "resting states is unresolved, not assumed physically absent."
    )
    mobile: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    reserve = cycle(rate=binding * contact * mobile / 2,
                    per_cycle=[move(1, contact, folded), spend(2, mobile)], publish_extent=True)
    recover = cycle(rate=release * folded,
                    per_cycle=[move(1, folded, contact), form(2, mobile)])


contact = cell.stock(cytosol, "sarcomeric_mybpc3_available_contacts", U)
folded = cell.stock(cytosol, "mybpc3_supported_myh7_pairs", U)
parts: tuple[Component, ...] = (RestingPairs(mobile=heads, contact=contact, folded=folded),)
# At equal permissive units vary MyBP-C contacts. Count mobile heads,
# MYL3-paused heads and twice folded with existing mobile supply/loss.
# Regulatory light chains remain on both heads during rest.
start: dict[Stock, Quantity] = {contact: 0 * U, folded: 0 * U}

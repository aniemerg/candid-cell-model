"""Q96MG2, PMIDs 12871958 and 22927026, JP45 association with
Cav1.1. PMC2148430 reports lower functional channel density in
mouse muscle without JP45. Compare RyR1 release at fixed receptor
number across JP45 inputs. Supply a distinct prepositioning cohort
instead of the corresponding directly delivered channel pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_cav11 import shut
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionalRetention(Component):
    source = (
        "Test increased junctional availability as an effective capture "
        "step. Assume one SR JP45 contact retains one opposing assembled "
        "channel through all gating states. Borrow 1 T unit-stock assembly "
        "scale. No shift in gating voltage inferred. CASQ1 permissive."
    )
    contact: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    retain = cycle(rate=capture * contact * channel,
                   per_cycle=[move(1, channel, positioned), spend(1, contact)], publish_extent=True)


contact = cell.stock(cytosol, "sr_junction_jsrp1", U)
channel = cell.stock(cytosol, "tubular_unpositioned_cpx8740", U)
parts: tuple[Component, ...] = (
    JunctionalRetention(contact=contact, channel=channel, positioned=shut),
)
start: dict[Stock, Quantity] = {contact: 0 * U, channel: 0 * U}

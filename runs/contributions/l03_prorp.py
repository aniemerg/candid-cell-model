"""Q7L0Y3 PMID 18984158 and doi:10.1038/s41594-021-00637-y.
PRORP is the catalytic RNase P subunit recruited to TRMT10C and
SDR5C1. Track a finite pre-Lys tRNA cohort with the 3' processing
state already matched to the l03_trmt10c input. Follow cleavage
before methylation in this cohort without requiring universal order.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_trmt10c import active, sdr5c1, unmarked
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LeaderRelease(Component):
    source = (
        "Use the same rapid TRMT10C-SDR5C1 approximation as PurineNine. "
        "Assume comparable 1 U recruitment scale for PRORP and dilute "
        "RNA with 1/T cleavage at 1 U ternary enzyme. Buffer Mg and water. "
        "No SAM is consumed until the subsequent methylation."
    )
    reader: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    affinity = parameter(1 * U, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    _pair = reader * partner / (affinity + reader + partner)
    _complex = _pair * nuclease / (affinity + _pair + nuclease)
    cleave = cycle(
        rate=activity * _complex * precursor,
        per_cycle=[spend(1, precursor), form(1, leader), form(1, trimmed)], publish_extent=True,
    )


prorp = cell.stock(matrix, "active_prorp", U)
precursor = cell.stock(matrix, "mt_lys_with_5p_leader", U)
leader = cell.stock(matrix, "mt_lys_5p_leader", U)
route = LeaderRelease(reader=active, partner=sdr5c1, nuclease=prorp,
                      precursor=precursor, leader=leader, trimmed=unmarked)
parts: tuple[Component, ...] = (
    route,
    synthesis(prorp, 0.1 * U / T, source="Balance unit mature PRORP delivery."),
    degradation(prorp, 0.1 / T, source="Borrow TRMT10C mean lifetime."),
)
# Vary PRORP with equal precursor. Leaders count newly delivered
# methylation substrates even if limited SAM restricts PUS1 input.
start: dict[Stock, Quantity] = {prorp: 1 * U, precursor: 0 * U, leader: 0 * U}

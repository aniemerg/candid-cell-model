"""Q12931 PMID 23747254 supports TRAP1 association with SDH and
reduced activity in cell models. Test a conditional matrix interaction
without inferring basal occupancy. Assume fully inhibited bound enzyme
as an upper bound, independent of the direction of electron transfer.
PMC5550277 supports two ATP hydrolyses per TRAP1 dimer cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_sdhb import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TrapResidence(Component):
    source = (
        "Assume one dimer per intact matrix-facing SDH, unit encounter "
        "at reference inputs and sequential 1 T hydrolyses. Lump ATP "
        "loading and ADP return into each transition. Couple release "
        "to completion as an assumption. No client loss while held."
    )
    helper: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * helper * client,
                    per_cycle=[move(1, client, held), spend(1, helper)])
    first = cycle(rate=rate_constant * held * atp,
                  per_cycle=[move(1, held, intermediate), move(1, atp, adp), form(1, pi)])
    finish = cycle(rate=rate_constant * intermediate * atp,
                   per_cycle=[move(1, intermediate, client), form(1, helper),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


free, held, intermediate = (
    cell.stock(matrix, name, U) for name in ("trap1_dimer", "trap1_sdh", "trap1_sdh_after_first")
)
parts: tuple[Component, ...] = (
    TrapResidence(helper=free, client=active, held=held, intermediate=intermediate,
                  atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=active).named("assembled_sdh_access"),
    Access(pool=free).named("free_trap1_access"),
    synthesis(free, 0 * U / T, source="Optional preassembled TRAP1 pulse."),
    degradation(free, 0.693147 / (97.8955 * 6 * T), source=(
        "Borrow mean 95.791 and 100 h hepatocyte half-life PMID 29449567 row 5040 "
        "at l03_sdhb 10 min/T as a proxy for free dimer turnover.")),
)
# At matched SDHB compare Q reduction. Held and intermediate retain
# intact SDH. ATP spent equals twice finish plus intermediate increase.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U, intermediate: 0 * U}

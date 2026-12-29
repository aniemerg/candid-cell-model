"""MAR04206 substrate pair with a supported alternative human assignment.

P00568 and PMID 2551298 support ADP donation by AK1. Do not add ATP
phosphorylation of ThDP to TPK1. Compare the minor muscle route with
its absence at matched SLC25A19 and transketolase demand. ThTP
hydrolysis after forward transfer returns ThDP and releases Pi, so a
full loop changes ADP into AMP plus Pi. No net thiamine consumption.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ak1 import reaction, active, adp_c, amp
from runs.contributions.l10_thtpa import thtp, tpp_c


class ThiamineExchange(Component):
    source = (
        "PMID 2551298 purified porcine skeletal muscle AK1, ThDP Km "
        "0.83 mM and ADP 43 µM, assume 1 mM/U locally. PMC2257965 "
        "Table 1 pig muscle ATP/ThTP activity ratio 1.8 million. "
        "Use reciprocal as provisional relative turnover despite "
        "assay pH and species differences. Assume unit equilibrium "
        "and matched reverse scales in buffered Mg. Neglect enzyme "
        "occupancy by this minor route. No claim of dominant supply."
    )
    enzyme: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    weight = parameter(1 / 1800000, nonnegative=True)
    _rate = weight * reaction.turnover * enzyme / (
        (0.83 * U + diphosphate + triphosphate) * (0.043 * U + donor + spent)
    )
    transfer = cycle(rate=_rate * diphosphate * donor,
                     per_cycle=[move(1, diphosphate, triphosphate), move(1, donor, spent)],
                     publish_extent=True)
    reverse = cycle(rate=_rate * triphosphate * spent,
                    per_cycle=[move(1, triphosphate, diphosphate), move(1, spent, donor)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    ThiamineExchange(enzyme=active, diphosphate=tpp_c, triphosphate=thtp, donor=adp_c, spent=amp),
    Access(pool=thtp).named("cytosolic_thtp_access"),
)
start: dict[Stock, Quantity] = {}

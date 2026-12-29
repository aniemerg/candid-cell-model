"""O43294. PMID 18762808 reports physical Hic-5:SMAD7 interaction
and relief of SMAD2 inhibition in prostate cell models. Apply only to
a responsive stromal cohort. Hayashi et al., Cell S0092867400803037
support SMAD7 association with activated receptor. Follow existing
SMAD2/4 reporter RNA as a proxy, without assigning its promoter to
SERPINE1 or extrapolating to SMAD3-dependent transcription.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgfbr1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InhibitorBinding(Component):
    source = (
        "One SMAD7 per available partner. Assume mutually exclusive "
        "binding with the SMAD2/4 pairing rates, 1 T encounter at unit "
        "partner and 2 T residence. Only free receptor phosphorylates "
        "SMAD2 or undergoes basal loss. Omit longer-term changes in "
        "SMAD7 abundance during this pulse."
    )
    inhibitor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * inhibitor * partner,
                 per_cycle=[move(1, inhibitor, bound), spend(1, partner)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, inhibitor), form(1, partner)])


smad7, hic5, blocked, held = (
    cell.stock(cytosol, name, U) for name in (
        "available_smad7", "accessible_hic5", "smad7_tgfbr1", "smad7_hic5",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("active_tgfbr1_access"),
    Access(pool=smad7).named("smad7_access"),
    # SMAD7 here and MAPK15 in l01b_tgfb1i1_mapk15 both draw on accessible Hic-5.
    Access(pool=hic5).named("accessible_hic5_access"),
    InhibitorBinding(inhibitor=smad7, partner=active, bound=blocked).named("inhibit_tgfbr1"),
    InhibitorBinding(inhibitor=smad7, partner=hic5, bound=held).named("neutralize_smad7"),
)
# Compare early dual phosphorylation and reporter RNA at equal SMAD7
# and active receptor inputs across Hic-5 pulses. Sum free + held + blocked.
start: dict[Stock, Quantity] = {s: 0 * U for s in (smad7, hic5, blocked, held)}

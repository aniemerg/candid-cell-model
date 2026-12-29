"""GP-P61006-0010506. C9ORF72-SMCR8-WDR41 shortens the RAB8A-GTP lifetime.

The annotation cites PMID 27103069 (2016, abstract read), which reports
this complex as an exchange factor for RAB8A and RAB39B and finds that
neurons depleted of C9ORF72 accumulate p62. Later structures place SMCR8
Arg147 as a catalytic arginine finger and show the opposite activity.
PMID 32303654 and PMID 32521185 (2020, abstracts read) report GTP
hydrolysis on RAB8A and RAB11A in vitro. PMID 34145292 (2021, read at
PMC8213707) confirms it for RAB8A but needs about ten times more complex
than for ARF1, and leaves the function in cells open. The structural
direction is used here and the exchange claim is not.

l11_arf1 and l09_smcr8 have the complex acting on ARF1, ARF5 and ARF6
only. RAB8A-GTP now competes for the same units and returns to the
RAB8A-GDP pool, where RABIN8 can reload it. The active pool feeds PKD2
delivery and transferrin receptor recycling. PQLC2 docking of the
complex at arginine-poor lysosomes (l09_wdr41) spares RAB8A.

The step from RAB8A to autophagy is not known and is not represented.
Supply RAB8A-GTP and compare its decay and receptor recycling with and
without the complex. Count the held state in both the RAB8A and complex
totals. RAB8A starts at zero, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_rabin8 import active, resting
from runs.contributions.l09_smcr8 import SmcrCatalysis
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arf1 import gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab8Hydrolysis(SmcrCatalysis):
    source = (
        "PMID 34145292, purified proteins. RAB8A needed roughly tenfold more "
        "complex than ARF1, so take a tenth of the 0.5/(U T) ARF encounter "
        "of l09_smcr8. That puts the whole difference in capture, which is "
        "an assumption. Keep 1/T completion. Water buffered."
    )


held = cell.stock(cytosol, "smcr8_c9orf72_wdr41_rab8a_gtp", U)
# l11_rab8a owns the policy for active RAB8A and l09_wdr41 that for the complex.
parts: tuple[Component, ...] = (
    Rab8Hydrolysis(enzyme=gap, substrate=active, occupied=held, product=resting, pi=phosphate_c,
                   capture=0.05 / (U * T)).named("l09_smcr8_rab8a"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

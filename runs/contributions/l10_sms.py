"""P52788 RHEA:19973. PMID 18367445 human ternary structures support
dimeric SMS and product inhibition by MTA. Use catalytic site equivalents
in assembled dimers. The reported 38,800 total hepatocyte copies
(PMID 35579278 EV2) do not resolve competent sites or U. Maintain the
shared nucleocytosolic MTA convention. Each transfer retains one
polyamine backbone and one adenosyl group in MTA. Spermine reaches
SMOX while less spermidine remains for VPAT and DHPS.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l04_dtwd2 import mta
from runs.contributions.l09_atp13a2 import spermine
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_putrescine import dc_sam, spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpermineSynthesis(Component):
    source = (
        "Assume MTA competes at the aminopropyl donor site with 1 U "
        "inhibition scale. Choose 1 U substrate midpoints and 1/T "
        "turnover matching dilute SRM. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor + inhibitor)
             * acceptor / (1 * U + acceptor),
        per_cycle=[move(1, donor, inhibitor), move(1, acceptor, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_sms_dimer_sites", U)
reaction = SpermineSynthesis(enzyme=active, donor=dc_sam, acceptor=spermidine,
                             product=spermine, inhibitor=mta)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=dc_sam).named("aminopropyl_donor_access"),
    Access(pool=spermidine).named("cytosolic_spermidine_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }

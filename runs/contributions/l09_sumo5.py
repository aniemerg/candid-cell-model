"""G2XKQ0. PMID 27211601 reports PML modification and SUMO5
self-conjugation in human cell models. HGNC pseudogene annotation
makes endogenous supply uncertain. Supply only a conditional
mature modifier pulse. Follow the first two transfers through
a Lys18-linked dimer. Stop before nuclear body growth, remodeling
or replacement by SUMO2/3. Leave l09_rnf4.client distinct.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l10_sumo2 as s
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SumoFiveCharging(s.SumoCharging):
    source = (
        "Assume shared SAE1-UBA2, UBC9 and SUMO2 activation rates. "
        "One ATP to AMP and PPi per loaded modifier. Compare RXRA "
        "SUMO2 occupancy at equal free E1 and E2."
    )


class PmlConjugation(Component):
    source = (
        "Assume one accessible PML site and permissive ligase. "
        "Borrow 1 T unit donor transfer from RXRA for each step. "
        "Return UBC9 and retain one additional SUMO5 on the product."
    )
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    add = cycle(rate=transfer * substrate * charged,
                per_cycle=[move(1, substrate, product), move(1, charged, free)], publish_extent=True)


mature, loaded, charged, client, single, double = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "mature_sumo5", "sae1_uba2_sumo5", "ubc9_sumo5", "sumo5_accessible_pml",
        "pml_sumo5", "pml_di_sumo5",
    )
)
parts: tuple[Component, ...] = (
    SumoFiveCharging(e1=s.e1, thioester=loaded, sumo=mature, ubc9=s.free,
                     loaded=charged, atp=s.atp_c, amp=s.amp, ppi=s.ppi),
    Access(pool=charged).named("ubc9_sumo5_access"),
    PmlConjugation(substrate=client, product=single, charged=charged, free=s.free).named("pml_sumo5_prime"),
    PmlConjugation(substrate=single, product=double, charged=charged, free=s.free).named("pml_sumo5_extend"),
)
start: dict[Stock, Quantity] = {supply: 0 * U for supply in states}

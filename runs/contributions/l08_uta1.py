"""Q15849 isoform 1 RHEA:32799. Rat collecting duct localization
PMID 16959825 and expression studies PMID 18495802 motivate
phosphorylation-dependent accumulation and persistent basal
transport. Transfer direction to a human collecting duct pulse.
Treat one effective PKA mark as sufficient for enhanced delivery.

Compare apical urea exchange during equal luminal pulses at different
PKIG availability. Count luminal plus cytosolic urea, including any
ARG1 production without assuming renal ARG1 expression. No ATP is
spent on urea movement. One phosphate remains on each marked site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l06_arg1 import urea
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UreaDelivery(Component):
    source = (
        "Assume 1 T marking at unit PKA and ATP and fourfold faster "
        "marked delivery. Both surface forms have equal permeability "
        "borrowed from AQP3, equal reference volumes and dilute urea. "
        "Limit to initial delivery before retrieval and dephosphorylation."
    )
    kinase: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    slow = parameter(0.25 / T, nonnegative=True)
    fast = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    modify = cycle(rate=transfer * kinase * reserve * atp,
                   per_cycle=[move(1, reserve, marked), move(1, atp, adp)], publish_extent=True)
    traffic = flow(source=reserve, target=basal, rate=slow * reserve)
    deliver = flow(source=marked, target=recruited, rate=fast * marked)
    _rate = permeability * (basal + recruited)
    enter = flow(source=lumen, target=internal, rate=_rate * lumen, publish_total=True)
    leave = flow(source=internal, target=lumen, rate=_rate * internal, publish_total=True)


reserve, marked, basal, recruited, lumen = (
    cell.stock(cytosol, name, U) for name in (
        "uta1_reserve", "uta1_marked", "apical_uta1", "apical_marked_uta1", "collecting_duct_urea",
    )
)
route = UreaDelivery(kinase=pka, reserve=reserve, marked=marked, basal=basal,
                     recruited=recruited, internal=urea, lumen=lumen, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route, Access(pool=reserve).named("uta1_reserve_access"),
    synthesis(reserve, 0 * U / T, source="Optional collecting duct cohort."),
    degradation(reserve, 0.1 / T, source="Assume 10 T lifetime for undelivered unmarked sites."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (reserve, marked, basal, recruited, lumen)}

"""Q9H0X9. PMID 26206935 supports PI4P-dependent recruitment
and PS/PI4P exchange by ER ORP5. Model indirect cholesterol return
through l09_gramd1b as PM PS rises. PMID 21220512 suggests an
endosomal role, but l09_npc2 already routes that sterol to ER
without an explicit limiting-membrane pool. Avoid duplicate export.
Compare GRAMD1B loading at matched PM sterol and PI4P pulses.
PS in both membranes sums to the same total across this exchange.
SAC1 can hydrolyze the returned PI4P.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_orp8 import OrpExchange, er_ps, pm_ps, pm_pip, er_pip
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ORP5Contact(Component):
    source = (
        "Assume nondepleting PH-domain sensing of PM PI4P. Borrow "
        "1 U recruitment scale from GRAMD1B. At unit PI4P contact "
        "formation and retreat each take 1 T. Remain ER anchored."
    )
    available: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    recruitment = parameter(2 / T, nonnegative=True)
    retreat = parameter(1 / T, nonnegative=True)
    engage = flow(source=available, target=contact,
                  rate=recruitment * available * signal / (1 * U + signal))
    release = flow(source=contact, target=available, rate=retreat * contact)


available = cell.stock(cytosol, "er_available_orp5", U)
contact = cell.stock(cytosol, "er_pm_contact_orp5", U)
parts: tuple[Component, ...] = (
    ORP5Contact(available=available, contact=contact, signal=pm_pip),
    OrpExchange(carrier=contact, er_ps=er_ps, pm_ps=pm_ps, pm_pip=pm_pip,
                er_pip=er_pip).named("orp5_countertransport"),
    Access(pool=available).named("orp5_free_access"),
    synthesis(available, 0 * U / T, source="Optional extra carrier pulse at fixed ORP8."),
    degradation(available, 0.02 / T, source="Borrow ORP8 50 T lifetime while undocked."),
)
start: dict[Stock, Quantity] = {available: 0 * U, contact: 0 * U}

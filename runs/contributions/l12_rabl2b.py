"""Q9UNT1, PMID 28428259 and 28625565. CEP19 and IFT74:81
occupancy of GTP-RABL2B is mutually exclusive. PMID 37606072 supports
IFT-mediated GAP activity. Follow a subset of tubulin-carrying entries,
without making RABL2B obligatory or assuming tubulin is its direct cargo.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import empty, soluble, loaded
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalTransfer(Component):
    source = (
        "Assume stable CEP19 capture until handoff and one RABL2B per "
        "loaded module. Match l06_ift74 loading at unit occupied CEP19. "
        "Share its existing l08_ift81 tubulin gate. Assume 0.5 T hydrolysis "
        "delay before common transit, rapid GDP-protein return and buffered water."
    )
    basal: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    entering: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(2 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(2 / T, nonnegative=True)
    dock = cycle(rate=capture * basal * active,
                 per_cycle=[spend(1, active), move(1, basal, docked)])
    launch = cycle(rate=transfer * docked * sites * cargo,
                   per_cycle=[move(1, docked, basal), move(1, sites, entering), spend(1, cargo)])
    reset = cycle(rate=hydrolysis * entering,
                  per_cycle=[move(1, entering, released), form(1, inactive), form(1, pi)],
                  publish_extent=True)


basal, active, docked, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "basal_cep19", "rabl2b_gtp", "cep19_rabl2b_gtp", "rabl2b_gdp",
    )
)
entering = cell.stock(cilium, "rabl2b_gtp_ift74_81_tubulin", U)
reaction = BasalTransfer(basal=basal, active=active, docked=docked, sites=empty, cargo=soluble,
                         entering=entering, released=loaded, inactive=inactive, pi=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
# Entering holds one IFT pair, one dimer and one GTP-bound RABL2B.
start: dict[Stock, Quantity] = {s: 0 * U for s in (basal, active, docked, inactive, entering)}

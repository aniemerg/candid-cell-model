"""Short renal epithelial cohort with cytosol-facing polycystin-1 tails.

P51817 rows 298718–9, PMID 19367327 on PRKX and polycystin-1 in
developing kidney. Compare equal cAMP pulses with and without accessible
tails. Each modified tail competes for one ATP with adenylyl cyclase
and returns one ADP. Keep the sum of tail states fixed over the pulse.
No effect on the separate homomeric PKD2 channels is inferred.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount,
    share,
)
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrkxPulse(Component):
    source = (
        "Borrow l03_pkig activation and deactivation scales, assuming "
        "a buffered regulatory partner and negligible cAMP sequestration. "
        "One effective acceptor per tail, no reversal in this pulse. "
        "Assume 1 T modification time at unit active kinase and ATP."
    )
    signal: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activation = parameter(1 / (U * T), nonnegative=True)
    reversal = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    enable = flow(source=latent, target=active, rate=activation * latent * signal)
    reset = flow(source=active, target=latent, rate=reversal * active)
    modify = cycle(
        rate=transfer * active * substrate * donor,
        per_cycle=[move(1, substrate, modified), move(1, donor, spent)],
        publish_extent=True,
    )


latent = cell.stock(cytosol, "regulated_prkx", U)
active = cell.stock(cytosol, "active_prkx", U)
tail = cell.stock(cytosol, "accessible_polycystin1_tail", U)
product = cell.stock(cytosol, "phospho_polycystin1_tail", U)
pulse = PrkxPulse(signal=camp, latent=latent, active=active, substrate=tail,
                  modified=product, donor=atp_c, spent=adp_c)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    pulse,
    synthesis(latent, 0.05 * U / T, source="Assume synthesis maintains 1 U total PRKX."),
    *(degradation(e, 0.05 / T, source="Assume 20 T lifetime in either state.")
      for e in (latent, active)),
    SharedDraw(pool=latent).named("cytosol_regulated_prkx_shared_draw"),
)
# Supply tails only for the illustrative renal cohort.
start: dict[Stock, Quantity] = {latent: 1 * U, active: 0 * U, tail: 0 * U, product: 0 * U}

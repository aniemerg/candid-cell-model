"""Compare AAK1 access and SPOPL substrate during an FCHO1 pulse.

Each primed site retains FCHO1, EPS15 and an AP2 tetramer. The
handoff transfers AP2 to an EPN3 lattice and restores the intact
FCHO1-EPS15 site for reuse or dissociation. Count EPS15 throughout
as part of the exchangeable client balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_eps15 import bound
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l11_epn3 import coated
from runs.contributions.l11_gapvd1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FchoPriming(Component):
    source = (
        "R-HSA-8862280 PMID 20448150 and PMC4731787 FCHo nucleation "
        "and EPS15-dependent AP2 recruitment. Select FCHO1 within the "
        "existing early complex. Assume one AP2 tetramer with either "
        "alpha isoform per site. Treat handoff as an additional route "
        "alongside direct AP2 association. Choose 1 T encounters and "
        "2 T residence as for EPS15. Share above two pools/T. Use the "
        "assembled AP2 cohort since hepatocyte chain totals and lifetimes "
        "do not determine pit stoichiometry or residence."
    )
    site: Stock = reads_amount(U)
    ap2: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    site_access = share(site, capacity=ceiling * site, grant=proportional)
    adaptor_access = share(ap2, capacity=ceiling * ap2, grant=proportional)
    exits = share(primed, capacity=ceiling * primed, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * site * ap2, per_cycle=[move(1, site, primed), spend(1, ap2)])
    release = cycle(rate=escape * primed, per_cycle=[move(1, primed, site), form(1, ap2)])
    handoff = cycle(rate=transfer * primed * lattice,
                    per_cycle=[move(1, primed, site), move(1, lattice, mature)], publish_extent=True)


primed = cell.stock(cytosol, "early_fcho1_eps15_ap2", U)
parts: tuple[Component, ...] = (
    FchoPriming(site=bound, ap2=free, primed=primed, lattice=coated, mature=competent),
)
start: dict[Stock, Quantity] = {primed: 0 * U}

"""Human-GEM 2.2.0 MAR06930 (CC BY 4.0), RHEA:33102.
Use cytosolic SAT1 with the existing spermine and acetyl-CoA
pools. No evidence assumed for a separate peroxisomal enzyme.
Compare SMOX and spermidine acetylation during an ATP13A2 pulse.
Bound material holds one spermine and one SAT1 site. Acetylation
preserves CoA and the polyamine skeleton.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_atp13a2 import spermine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ssat import active, donor, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpermineAcetylation(Component):
    source = (
        "PMC2518666 human SAT1. Model effective spermine capture "
        "at 1/(U T) and 1/T escape without fixing microscopic order. "
        "Borrow l10_ssat turnover and 1 U CoA scales. Retain GEM "
        "reverse at assumed 0.001 relative activity, unsupported "
        "as appreciable cellular flux. Buffer protons."
    )
    sites: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bias = parameter(0.001, nonnegative=True)
    _scale = turnover / (1 * U + donor + free)
    capture = cycle(rate=association * sites * amine,
                    per_cycle=[move(1, amine, held), spend(1, sites)])
    escape = cycle(rate=release * held, per_cycle=[move(1, held, amine), form(1, sites)])
    transfer = cycle(rate=_scale * held * donor,
                     per_cycle=[move(1, held, product), move(1, donor, free), form(1, sites)],
                     publish_extent=True)
    recover = cycle(rate=bias * _scale * sites * free * product / (1 * U + product),
                    per_cycle=[move(1, product, held), move(1, free, donor), spend(1, sites)],
                    publish_extent=True)


held = cell.stock(cytosol, "sat1_spermine", U)
n1 = cell.stock(cytosol, "n1_acetylspermine", U)
parts: tuple[Component, ...] = (
    SpermineAcetylation(sites=active, amine=spermine, held=held, donor=donor, free=coa, product=n1),
    Access(pool=spermine).named("cytosolic_spermine_access"),
    Access(pool=active).named("sat1_site_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, n1: 0 * U}

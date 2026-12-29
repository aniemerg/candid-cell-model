"""Q96P48, PMID 11804590 and 19666464. ARAP1 acts on ARF5.
PH domain engagement can stimulate GAP activity independently of
recruitment. Assume access of already membrane-localized ARAP1 to
the IQSEC1 pool. Resolve only the lipid-dependent increment over
the pre-existing basal hydrolysis. Omit Rho substrates and PI(3,4)P2.

At matched surface beta1 and ARF5 compare uptake with variable
ARAP1. Every stimulated hydrolysis releases Pi and leaves GDP on
ARF5. Exchange nucleotides remain buffered as in l11_iqsec1. Include
one PIP3 and one ARAP1 per engaged complex. Neither spent by catalysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_iqsec1 import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArapActivation(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Match 1/T basal hazard at 1 U engaged GAP. Assume one accessible
    # lipid site with 1 T residence and 1 U dissociation scale.
    ceiling = parameter(2 / T, nonnegative=True)
    enzymes = share(free, capacity=ceiling * free, grant=proportional)
    substrates = share(active, capacity=ceiling * active, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * free * lipid, per_cycle=[move(1, free, engaged), spend(1, lipid)])
    release = cycle(rate=off * engaged, per_cycle=[move(1, engaged, free), form(1, lipid)])
    reset = cycle(rate=activity * engaged * active, per_cycle=[move(1, active, resting), form(1, pi)],
                  publish_extent=True)


free = cell.stock(cytosol, "surface_available_arap1", U)
engaged = cell.stock(cytosol, "arap1_pi345p3", U)
parts: tuple[Component, ...] = (
    ArapActivation(free=free, lipid=pip3, engaged=engaged, active=gtp, resting=gdp, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Optional membrane cohort."),
    degradation(free, 0.1 / T, source="Assume IQSEC1 lifetime while free and protection while engaged."),
)
start: dict[Stock, Quantity] = {free: 0 * U, engaged: 0 * U}

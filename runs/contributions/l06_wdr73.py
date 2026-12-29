"""A closed WDR73 cohort partitions between two cytoplasmic states.

With 0.25 U INTS11 supplied, compare 0 and 0.5 U pole-associated
recruitment capacity. Inspect productive Pol II and precursor synthesis.
The competition is hypothetical. This is neither a mitotic transcription
model nor a claim of direct binding to tubulin.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import accessibility as pol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class IntegratorAssembly(Component):
    source = (
        "Q6P4I2 row 489602 (colocalization, IDA) motivates reversible "
        "recruitment only. Rows 489607, 489610 and PMID 39032489, human "
        "cleavage module assembly. Track INTS11 through an inactive "
        "WDR73 intermediate. Pool INTS9, BRAT1 exchange, IP6 availability, "
        "import and INTS4 incorporation into maturation. Assume rapid "
        "partner supply. At 0.5 U site or client assume 1/T recruitment "
        "and 1 T residence, sharing demand proportionally above 4/T."
    )
    free: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    return_rate = parameter(1 / T, nonnegative=True)
    association = parameter(2 / (U * T), nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=recruitment * free * sites,
                    per_cycle=[spend(1, free), spend(1, sites), form(1, localized)])
    release = cycle(rate=return_rate * localized,
                    per_cycle=[spend(1, localized), form(1, free), form(1, sites)])
    bind = cycle(rate=association * free * client,
                 per_cycle=[spend(1, free), spend(1, client), form(1, bound)])
    mature = cycle(rate=maturation * bound,
                   per_cycle=[spend(1, bound), form(1, free), form(1, active)],
                   publish_extent=True)


class IntegratorTermination(Component):
    source = (
        "PMID 39032489 and PMC7427568, human nascent RNA cleavage. "
        "Assume cleavage releases one paused polymerase for immediate "
        "reuse. Short fragments leave the tracked inventory. Ignore "
        "locus specificity. At 0.2 U enzyme match the basal 0.2/T "
        "productive exit and share excess requests above 4/T."
    )
    enzyme: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(paused, capacity=ceiling * paused, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    terminate = flow(source=paused, target=free, rate=activity * enzyme * paused, publish_total=True)


wdr73 = cell.stock(cytosol, "available_wdr73", U)
sites = cell.stock(cytosol, "wdr73_pole_sites", U)
localized = cell.stock(cytosol, "pole_associated_wdr73", U)
ints11 = cell.stock(cytosol, "unassembled_ints11", U)
bound = cell.stock(cytosol, "wdr73_ints11", U)
active = cell.stock(nucleus, "active_integrator", U)
assembly = IntegratorAssembly(
    free=wdr73, sites=sites, localized=localized, client=ints11, bound=bound, active=active,
)
termination = IntegratorTermination(enzyme=active, paused=pol.paused, free=pol.free)
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime after pulse-dependent assembly.")
parts: tuple[Component, ...] = (assembly, termination, loss)
start: dict[Stock, Quantity] = {
    wdr73: 0.25 * U, sites: 0 * U, localized: 0 * U, ints11: 0 * U, bound: 0 * U, active: 0 * U,
}

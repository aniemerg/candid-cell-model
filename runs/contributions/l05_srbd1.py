"""Q8N5C6. Human mitotic chromosome localization PMID 39955279
supports SRBD1-dependent TOP2A retention. Use conditional SRBD1-positive
axis sites, one dimer per site as an effective occupancy, without
asserting direct binding. Count arm links separately from centromere
links. Borrow l10_top2a strand passage, paired ATP hydrolysis and
the same free enzyme supply. Assume 1/T capture at unit sites, 2 T
residence and shared 2/T availability for localization and loss.
A closed site pulse represents one mitotic window."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import proportional, share
from runs.contributions import l10_top2a as top


class AxisRetention(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    resolved: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(dimer, capacity=ceiling * dimer, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    localize = cycle(rate=binding * sites * dimer,
                     per_cycle=[spend(1, sites), spend(1, dimer), form(1, bound)])
    escape = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, dimer), form(1, sites)])


sites = cell.stock(nucleus, "srbd1_mitotic_axis_sites", U)
bound = cell.stock(nucleus, "srbd1_axis_top2a", U)
linked = cell.stock(nucleus, "arm_last_link", U)
resolved = cell.stock(nucleus, "decatenated_arms", U)
reaction = AxisRetention(
    sites=sites,
    bound=bound,
    linked=linked,
    resolved=resolved,
    dimer=top.dimer,
)
parts: tuple[Component, ...] = (reaction, top.CentromereResolution(
    localized=bound, linked=linked, resolved=resolved, atp=top.atp_c, adp=top.adp_c, pi=top.phosphate_c,
).named("axis_resolution"),)
start: dict[Stock, Quantity] = {
    sites: 0 * U,
    bound: 0 * U,
    linked: 0 * U,
    resolved: 0 * U,
}

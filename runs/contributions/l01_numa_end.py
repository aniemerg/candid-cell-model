"""Reactome R-HSA-380316. PMID 29185983, mammalian mitotic
spindles. Use noncentrosomal ends for free spindle minus ends in a
mitotic pulse. Compare cortical motor recruitment as end availability
changes. Both end states hold one polymer dimer, end and NuMA dimer.
Only the second holds dynein and dynactin. No motor stepping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l12_camsap2 import end
from runs.contributions.l12_numa1 import numa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleEndMotor(Component):
    source = ("Use CAMSAP2 contact footprint and cortical NuMA effective "
              "1:1 motor to dynactin ratio. Assume 1 T encounters at unit "
              "partners and 2 T residence at each reversible step.")
    site: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=on_rate * site * lattice * factor,
                 per_cycle=[move(1, site, anchored), spend(1, lattice), spend(1, factor)])
    undock = cycle(rate=off * anchored,
                   per_cycle=[move(1, anchored, site), form(1, lattice), form(1, factor)])
    load = cycle(rate=on_rate * anchored * motor * adaptor,
                 per_cycle=[move(1, anchored, loaded), spend(1, motor), spend(1, adaptor)],
                 publish_extent=True)
    release = cycle(rate=off * loaded,
                    per_cycle=[move(1, loaded, anchored), form(1, motor), form(1, adaptor)])


bound = cell.stock(cytosol, "numa_minus_end", U)
loaded = cell.stock(cytosol, "numa_minus_end_dynein_dynactin", U)
parts: tuple[Component, ...] = (
    SpindleEndMotor(site=end, lattice=polymer, factor=numa, anchored=bound,
                    motor=dynein, adaptor=dynactin, loaded=loaded),
    Access(pool=bound).named("numa_minus_end_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, loaded: 0 * U}

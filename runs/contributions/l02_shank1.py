"""Optional postsynaptic NMDA receptor complexes, in cytosolic equivalents.

Q9Y566 781019 (ISS), 781037 (IEA). Neuron S0896627300808090 reports
Shank/GKAP/PSD-95 association in heterologous cells and rat brain,
and cortactin binding. Extrapolate to SHANK1. Count one accessible
adapter set per receptor, not direct receptor binding. No channel flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PostsynapticRetention(Component):
    source = (
        "Assume initial docking to a receptor-associated adapter set, then "
        "reversible trapping via implicit cortactin. Polymer amount proxies "
        "available tracks without consuming actin. Only untrapped units "
        "dissociate. Symmetric synthetic docking rates at 1 U, with 2 T "
        "mean residence in each bound state absent further association."
    )
    mobile: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    anchor = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * mobile * accessible,
                 per_cycle=[spend(1, mobile), spend(1, accessible), form(1, docked)])
    detach = cycle(rate=off * docked,
                   per_cycle=[spend(1, docked), form(1, mobile), form(1, accessible)])
    trap = cycle(rate=anchor * tracks * docked, per_cycle=[spend(1, docked), form(1, retained)])
    escape = cycle(rate=release * retained, per_cycle=[spend(1, retained), form(1, docked)])


mobile, accessible, docked, retained = (
    cell.stock(cytosol, "shank1_" + name, U)
    for name in ("mobile", "nmdar_sites", "docked", "retained")
)
partition = PostsynapticRetention(mobile=mobile, accessible=accessible, docked=docked,
                                  tracks=filament, retained=retained)
# Owner policy for the adapter sets, which SHANK3 docking (l06_shank3) also takes.
parts: tuple[Component, ...] = (partition, Access(pool=accessible).named("shank1_nmdar_sites_access"))
# Conserved half-unit scaffold against a prospective unit receptor pulse.
start: dict[Stock, Quantity] = {mobile: 0.5 * U, accessible: 0 * U, docked: 0 * U, retained: 0 * U}

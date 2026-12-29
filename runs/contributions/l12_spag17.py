"""Reactome 99 R-HSA-9996511 and R-HSA-9996865. Mouse
respiratory cilia findings (PMID 23418344) motivate structural
stabilization in this motile-airway comparison. Test ordered release
as a hypothesis. Apply no direct beat multiplier. SPAG17 occupancy
delays tubulin return for other IFT74 cargo uses.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spag16 import pair, joined, linker
from runs.nuclear_inventory import cell


class ProjectionAssembly(Component):
    source = (
        "One functional set per bridged segment. Assume last-in first-out "
        "dissociation. Match l12_spag16 unit-input binding at 1/T and "
        "l12_ccdc39 release at 0.1/T. Share labile intermediates at 2/T."
    )
    pair: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    seventeen: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    bridges = share(joined, capacity=limit * joined, grant=proportional)
    bases = share(base, capacity=limit * base, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    unbridge = cycle(rate=off * joined, per_cycle=[move(1, joined, pair), form(1, linker)])
    recruit = cycle(rate=capture * six * joined, per_cycle=[move(1, joined, base), spend(1, six)])
    detach = cycle(rate=off * base, per_cycle=[move(1, base, joined), form(1, six)])
    build = cycle(rate=capture * seventeen * base,
                  per_cycle=[move(1, base, scaffold), spend(1, seventeen)], publish_extent=True)
    release = cycle(rate=off * scaffold, per_cycle=[move(1, scaffold, base), form(1, seventeen)])


six, seventeen, base, scaffold = (
    cell.stock(cilium, name, U) for name in (
        "spag6_sets", "spag17_sets", "central_pair_spag16_spag6", "central_pair_spag16_spag6_spag17",
    )
)
assembly = ProjectionAssembly(pair=pair, linker=linker, joined=joined, six=six,
                              seventeen=seventeen, base=base, scaffold=scaffold)
parts: tuple[Component, ...] = (assembly,)
# Both base and scaffold hold one bridge and two tubulin allotments.
start: dict[Stock, Quantity] = {s: 0 * U for s in (six, seventeen, base, scaffold)}

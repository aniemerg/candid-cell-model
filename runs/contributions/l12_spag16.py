"""Reactome 99 R-HSA-9996294 and formation of the central
microtubule pair (events.jsonl 643). In a growing 9+2 cilium allocate
IFT74-delivered tubulin to two central singlets alongside doublet
repair. One cargo unit here represents a segment allotment as in
l06_ift74, not a literal whole singlet made from a dimer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import cargo
from runs.contributions.l08_dynein2 import cilium
from runs.nuclear_inventory import cell


class CentralPair(Component):
    source = (
        "Assume a supplied nucleation position recruits two equal tubulin "
        "allotments. Unbridged segments can return to the cargo pool. "
        "SPAG16 delays loss until release in l12_spag17. Assume 0.5/T growth "
        "at unit cargo, 0.25/T disassembly as for IFT74 cytosolic shrinkage "
        "and 1/T bridging at one U of SPAG16 sets. Copy number unresolved."
    )
    position: Stock = reads_amount(U)
    tubulin: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    growth = parameter(0.5 / (U * U * T), nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    grow = cycle(rate=growth * position * tubulin * tubulin,
                 per_cycle=[move(1, position, pair), spend(2, tubulin)])
    shrink = cycle(rate=loss * pair, per_cycle=[move(1, pair, position), form(2, tubulin)])
    bridge = cycle(rate=binding * pair * linker,
                   per_cycle=[move(1, pair, joined), spend(1, linker)], publish_extent=True)


position, pair, linker, joined = (
    cell.stock(cilium, name, U) for name in (
        "central_pair_positions", "unbridged_central_pairs", "spag16_sets", "central_pair_spag16",
    )
)
assembly = CentralPair(position=position, tubulin=cargo, pair=pair, linker=linker, joined=joined)
parts: tuple[Component, ...] = (assembly,)
# Count each pair and each joined position twice in delivered tubulin.
start: dict[Stock, Quantity] = {s: 0 * U for s in (position, pair, linker, joined)}

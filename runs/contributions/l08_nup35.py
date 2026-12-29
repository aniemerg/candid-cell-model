"""Q8N1F7, Reactome Nup93 complex R-HSA-9634183. Human Nup53
(NUP35) supports NUP93 complex formation (PMID 15703211).
Nup53-Nup155 contacts are important for assembly (PMID 24363447).

Count envelope-accessible subunits on the cytosolic index of
l08_nup93. Supply free subunits instead of assembled complexes.
The existing scaffold consumes 32 completed units per pore, then
recruits central channels affecting XPOT transit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_nup93 import nup93
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InnerPoreAssembly(Component):
    source = (
        "Assume one of each subunit per modeled NUP93 complex. Resolve "
        "NUP35-NUP155 contact before joint NUP93/NUP205 capture as an "
        "effective order. Use 1 T per stage at the 32 U reference supply. "
        "Pre-existing subunits retained during a short reassembly pulse."
    )
    small: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (32 * U * T), nonnegative=True)
    completion = parameter(1 / (1024 * U * U * T), nonnegative=True)
    anchor = cycle(rate=capture * small * partner,
                   per_cycle=[move(1, small, pair), spend(1, partner)], publish_extent=True)
    complete = cycle(rate=completion * pair * linker * large,
                     per_cycle=[move(1, pair, assembled), spend(1, linker), spend(1, large)],
                     publish_extent=True)


small, partner, pair, linker, large = (
    cell.stock(cytosol, name, U) for name in
    ("nup35", "nup155", "nup35_nup155", "free_nup93", "nup205")
)
route = InnerPoreAssembly(small=small, partner=partner, pair=pair, linker=linker,
                          large=large, assembled=nup93)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (small, partner, pair, linker, large)}

"""Anchor a chromatin-associated pore seed to the reforming envelope.

Reactome R-HSA-9618378 assigns 16 POM121 per seed. PMID 25602437
supports recruitment through the NUP133-containing Y assembly and
PMID 18316408 places it before barrier establishment. Compare NUP93
recruitment at fixed chromatin seeds and different membrane POM121
supplies. Count 16 copies per anchored seed including later pore states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_nup93 import seed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pom121Anchoring(Component):
    source = (
        "Assume one T to complete anchoring at 16 U POM121 as for "
        "downstream scaffold completion. Collapse partial binding, "
        "with persistent attachment over the pulse."
    )
    chromatin: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    completion = parameter(1 / T, nonnegative=True)
    attach = cycle(rate=completion * chromatin * membrane / (16 * U),
                   per_cycle=[move(1, chromatin, anchored), spend(16, membrane)],
                   publish_extent=True)


chromatin = cell.stock(cytosol, "nup107_160_ahctf1_chromatin", U)
membrane = cell.stock(cytosol, "ne_pom121", U)
route = Pom121Anchoring(chromatin=chromatin, membrane=membrane, anchored=seed)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {chromatin: 0 * U, membrane: 0 * U}

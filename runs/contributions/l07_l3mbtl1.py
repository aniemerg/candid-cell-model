"""A reversible L3MBTL1 bridge on H4K20me1 can oppose H3-driven opening.

R03 CPX-469 Description, ECO:0000353. Trojer et al., Cell 2007,
PMID 17540172, found methylation-dependent array compaction and simultaneous
association with at least two nucleosomes. Use the minimum bridge of two
nucleosomes and assume one eligible H4K20me1 per participant. The two
marks need not be directly contacted by two separate binding pockets.
The model omits H1 and other methyl states. Neither the complex roster's
(0) counts nor any H3/H4 positional correlation is inferred.

Consider one U of eligible positions on the existing four U H4 cohort.
Conserve this marked subset and preassembled, noncatalytic readers during
the short run. Synthetic mass action absorbs proximity and orientation.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs import accessibility as ac
from runs.nuclear_inventory import cell, nucleus


class L3mbtl1Bridge(Component):
    source = (
        "CPX-469 and PMID 17540172. At 1 U each assume assembly in 1 T and "
        "mean residence 2 T. Compare zero assembly at unchanged H3 writing."
    )
    reader: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closing: Flow = reads_flow(U / T)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    compaction = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(
        rate=assembly * reader * sites * sites,
        per_cycle=[spend(2, sites), spend(1, reader), form(1, bridge)],
    )
    detach = cycle(
        rate=release * bridge,
        per_cycle=[spend(1, bridge), form(1, reader), form(2, sites)],
    )
    # Add a separate contribution to the same closing flux. Equal nominal
    # strength per bridge and per H2Aub signal is a synthetic comparison.
    close = control(target=closing, replace=closing.baseline + compaction * bridge * opened)


h4k20me1 = cell.stock(nucleus, "available_h4k20me1", U)
reader = cell.stock(nucleus, "free_l3mbtl1_complex", U)
bridge = cell.stock(nucleus, "l3mbtl1_h4k20me1_bridge", U)
start: dict[Stock, Quantity] = {h4k20me1: 1 * U, reader: 0.5 * U, bridge: 0 * U}
binding = L3mbtl1Bridge(
    reader=reader, sites=h4k20me1, bridge=bridge,
    opened=ac.opened, closing=ac.compaction.compact,
)
parts: tuple[Component, ...] = (binding,)

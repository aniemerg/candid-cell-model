"""Competing assembly of the minor 25S particle from the same nuclear U5.

R03 CPX-26500 Description (ECO:0005547, inferred) and Schneider et al.,
Mol Cell Biol 22:3219–3229 (2002), human nuclear extract sedimentation
and immunodepletion, support U4atac/U6atac joining U5 through a shared
61K factor. Assume this factor is available. Count one intact minor pair
and one shared U5 equivalent per particle. U5 conservation now includes
the minor tri-particle and committed minor pre-B and B alongside free
U5 and all major and minor U5-bearing intermediates.

The small pair pool (1% of the starting major U4 pool) illustrates low
availability. It is not an estimate from intron frequency. Assume the
same association scale as the major route at 2/(U T) and lump recycling
to intact constituents at 1/T. Omit particle synthesis, RNA turnover and
detailed disassembly over the short pulse. No major transcript is assigned
a minor intron.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l04_u46 as major
from runs.nuclear_inventory import cell, nucleus


class MinorAssembly(Component):
    source = "CPX-26500. Assume proportional sharing of mobile U5 at high combined demand."
    pair: Stock = reads_amount(U)
    u5: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(u5, capacity=ceiling * u5, grant=proportional)
    loading = parameter(2 / (U * T), nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    join = cycle(
        rate=loading * pair * u5,
        per_cycle=[spend(1, pair), spend(1, u5), form(1, tri)],
        publish_extent=True,
    )
    recycle = cycle(
        rate=recovery * tri,
        per_cycle=[spend(1, tri), form(1, pair), form(1, u5)],
        publish_extent=True,
    )


pair = cell.stock(nucleus, "u4atac_u6atac", U)
tri = cell.stock(nucleus, "u4atac_u6atac_u5", U)
assembly = MinorAssembly(pair=pair, u5=major.u5, tri=tri)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {pair: 0.01 * U, tri: 0 * U}

"""R-HSA-1630306. Can keratan processing delay ganglioside turnover?

Select mature lysosomal GLB1 without extrapolating to GLB1-like
paralogs. Follow an internalized short fragment with unsulfated
terminal beta-Gal and one adjacent GlcNAc-6-sulfate. NBK20729
motivates successive nonreducing-end processing. Require GNS removal
of this sole sulfate to expose a neutral beta-GlcNAc terminus for
Hex B. Keep separate from the alpha-linked HS substrate of NAGLU.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gns import gns, sulfate
from runs.contributions.l09_gla import glb1, lysosome, sugar
from runs.contributions.l09_hexb import glycan
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class KeratanRemoval(Component):
    source = (
        "Assume one GLB1 active unit per chain. Use unit commitment "
        "and 1 T cut to approximate the 1 U midpoint used for LacCer. "
        "Borrow SGSH unit encounter for GNS. Buffer water and pH."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    sulfatase: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    remove = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * enzyme * chain, per_cycle=[spend(1, enzyme), move(1, chain, held)])
    cleave = cycle(rate=release * held,
                   per_cycle=[move(1, held, exposed), form(1, enzyme), form(1, gal)], publish_extent=True)
    desulfate = cycle(rate=remove * sulfatase * exposed,
                      per_cycle=[move(1, exposed, neutral), form(1, sulfate)], publish_extent=True)


chain, held, exposed = states = tuple(cell.stock(lysosome, name, U) for name in (
    "keratan_terminal_gal", "glb1_keratan", "keratan_terminal_glcnac6s",
))
parts: tuple[Component, ...] = (
    Access(pool=glb1).named("glb1_free_access"),
    KeratanRemoval(enzyme=glb1, chain=chain, held=held, exposed=exposed, gal=sugar,
                   sulfatase=gns, sulfate=sulfate, neutral=glycan),
)
# Vary fragment input and compare GM1 conversion and GlcNAc salvage.
# Held counts once toward GLB1 and chain. One galactose precedes
# one sulfate and one eligible neutral chain per completed passage.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

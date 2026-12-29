"""Additional nuclear primosome assembly at fixed sites and CST.
Set the preassembled pulse to zero to isolate this route. Count one
PRIM1 from the free pool through the primase pair, free and CST-bound
tetramer and both engaged states. Existing partial adenylate accounting
covers one internal incorporation only, excluding the initiating NTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_primosome import active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class PrimaseAssembly(Component):
    source = (
        "P49642 PMID 24043831, CPX-2087 and PMID 26975377 human "
        "primosome structures support one catalytic PRIM1 with PRIM2 "
        "and a POLA1:POLA2 module. Assume folded metal-loaded partners "
        "and pair-first accounting. Assume 1 T unit encounters and 2 T "
        "pair residence. Treat assembled complex as stable for the "
        "short l06_primosome pulse, with no free PRIM1 catalysis."
    )
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    associate = cycle(rate=bind * small * large, per_cycle=[move(1, small, pair), spend(1, large)])
    dissociate = cycle(rate=off * pair, per_cycle=[move(1, pair, small), form(1, large)])
    assemble = cycle(rate=bind * pair * polymerase,
                     per_cycle=[move(1, pair, tetramer), spend(1, polymerase)], publish_extent=True)


small, large, pair, polymerase = (cell.stock(nucleus, name, U) for name in
                                  ("free_prim1", "free_prim2", "prim1_prim2", "pola1_pola2"))
parts: tuple[Component, ...] = (
    synthesis(small, 0 * U/T, source="Optional PRIM1 nuclear arrival, other partners closed pulses."),
    degradation(small, 0.1/T, source="Assume 10 T free lifetime, five pair residences."),
    Access(pool=small).named("prim1_access"),
    Access(pool=pair).named("prim1_prim2_access"),
    PrimaseAssembly(small=small, large=large, pair=pair, polymerase=polymerase, tetramer=active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (small, large, pair, polymerase)}

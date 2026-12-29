"""Limit exocytosis through competition for free surface syntaxin-4.

A supplemental SNAP23 and VAMP2 pulse augments the preassembled ready
sets shared by GLUT4 and secretory vesicles. The existing fusion reactions
and NSF charge apply to both. Treat NSF reset as immediate re-pairing of
the same cognate set. The tracer counts incorporated partners by assembly
extent without assigning individual fusion events to this SNARE subtype.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l08_vamp5 import syntaxin
from runs.contributions.l11_exocyst import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceSnareAssembly(Component):
    source = (
        "R03 O00161 rows 11085 (IPI) and 11087 (IEA). PMID 10713150, "
        "3T3-L1 adipocytes, SNAP23 supports STX4 and VAMP2 association. "
        "Borrow order for a human GLUT4 pulse. Count one of each partner "
        "per available trans-SNARE set, excluding already paired molecules "
        "from the free inventories. Neglect turnover over this pulse. "
        "Use unit-input pairing and release scales from l11_exocyst and "
        "l11_cog. Allow up to two free STX4 pools per T across routes."
    )
    snap: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    engagement = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    syntaxin_access = share(stx, capacity=ceiling * stx, grant=proportional)
    pair_access = share(pair, capacity=ceiling * pair, grant=proportional)
    bind = cycle(
        rate=association * snap * stx,
        per_cycle=[spend(1, snap), spend(1, stx), form(1, pair)],
    )
    separate = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, snap), form(1, stx)],
    )
    assemble = cycle(
        rate=engagement * pair * vamp,
        per_cycle=[spend(1, pair), spend(1, vamp), form(1, competent)],
        publish_extent=True,
    )


snap = cell.stock(cytosol, "surface_snap23", U)
pair = cell.stock(cytosol, "snap23_stx4", U)
vamp = cell.stock(cytosol, "available_vamp2", U)
assembly = SurfaceSnareAssembly(snap=snap, stx=syntaxin, pair=pair, vamp=vamp, competent=ready)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {snap: 0 * U, pair: 0 * U, vamp: 0 * U}

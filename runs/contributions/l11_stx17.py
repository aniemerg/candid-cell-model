"""Nonstarved closed-carrier pulse. Replace some ready SNAP29
capacity with equal additional STX17, SNAP47 and VAMP7. Compare
lysosomal arrival and HEXB release. Count one of each chain in
primed and cis, and one STX17 and SNAP47 in pair. All cargo routes
draw on the same RAB2A ceiling and lysosome slots.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vamp7 import licensed
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternateAutophagicFusion(Component):
    source = (
        "P56962 PMID 23217709 STX17 recruitment and "
        "doi:10.1038/s41422-023-00916-x SNAP47 route in nonstarved "
        "cells. Assume permissive ATG8 and lipid recognition. Primed "
        "is one reserved partner set, with actual trans pairing only "
        "on contact. Use lysosomal VAMP7 as in STX7. Assume stable "
        "protein cohorts, 1 T unit association and 2 T disassembly "
        "before fusion, existing pairing scale, buffered water and "
        "one effective ATP per NSF reset as in STX7."
    )
    stx: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * stx * snap, per_cycle=[move(1, stx, pair), spend(1, snap)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, stx), form(1, snap)])
    reserve = cycle(rate=binding * pair * vamp, per_cycle=[move(1, pair, primed), spend(1, vamp)])
    leave = cycle(rate=release * primed, per_cycle=[move(1, primed, pair), form(1, vamp)])
    fuse = cycle(rate=ph.fusion.pairing * closed * primed * slot,
                 per_cycle=[move(1, closed, delivered), move(1, primed, cis),
                            move(1, slot, spent), form(1, outer)], publish_extent=True)
    reset = cycle(rate=turnover * cis * motor * atp,
                  per_cycle=[move(1, cis, stx), form(1, snap), form(1, vamp),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


stx, snap, pair, primed, cis = (
    cell.stock(cytosol, name, U) for name in (
        "available_stx17", "available_snap47", "stx17_snap47", "stx17_snap47_vamp7",
        "cis_stx17_snap47_vamp7",
    )
)
parts: tuple[Component, ...] = (
    AlternateAutophagicFusion(stx=stx, snap=snap, pair=pair, vamp=licensed, primed=primed,
                              closed=ph.closed, delivered=ph.delivered, slot=ph.lys.ready,
                              spent=ph.lys.spent, cis=cis, outer=ph.outer, motor=nsf,
                              atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=pair).named("stx17_snap47_access"),
    Access(pool=primed).named("stx17_snap47_vamp7_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (stx, snap, pair, primed, cis)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=stx).named("bl_l11_stx17_stx_access"),
)

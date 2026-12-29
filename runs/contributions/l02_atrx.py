"""CPX-26388 one ATRX per DAXX. PMC2922592 recombinant assembly
and mouse embryonic stem cell telomeric deposition support H3.3-H4
handling. Select ATRX association before capture and return the pair
intact after ATP-dependent deposition. Competes with HIRA and basal
DAXX handoff. Follow common K9 availability to SAGA without inferring
a telomere-specific transcript. Both paired states protect DAXX from
SPOP. Only loaded retains an undeployed H3.3-H4 equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_daxx import daxx, variant, k9_free, RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class AtrxDeposition(Component):
    source = (
        "Assume 1 T association at unit input and 2 T unloaded "
        "residence. Borrow CHD2 ATP half-scale and minimum charge "
        "of one ATP per dimer. Buffer vacant positions."
    )
    atrx: Stock = reads_amount(U)
    daxx: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    histones: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * atrx * daxx,
                 per_cycle=[move(1, atrx, pair), spend(1, daxx)])
    detach = cycle(rate=off * pair, per_cycle=[move(1, pair, atrx), form(1, daxx)])
    capture = cycle(rate=association * pair * histones,
                    per_cycle=[move(1, pair, loaded), spend(1, histones)])
    place = cycle(rate=turnover * loaded * atp / (atp + 1 * U),
                  per_cycle=[move(1, loaded, pair), form(1, deposited), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


free, pair, loaded = states = tuple(cell.stock(nucleus, name, U) for name in (
    "free_atrx", "atrx_daxx", "atrx_daxx_h33_h4",
))
parts: tuple[Component, ...] = (
    AtrxDeposition(atrx=free, daxx=daxx, pair=pair, histones=variant, loaded=loaded,
                   deposited=k9_free, atp=atp_c, adp=adp_c, pi=phosphate_c),
    RemodelerAccess(pool=free).named("atrx_free_access"),
    RemodelerAccess(pool=pair).named("atrx_daxx_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear delivery."),
    degradation(free, 0.05 / T, source="Borrow CHD2 lifetime for free ATRX."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

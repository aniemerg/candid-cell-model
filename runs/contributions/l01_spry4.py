"""PMID 12717443, mammalian SPRY4 suppresses Ras-independent
VEGF activation of RAF1. Restrict to an endothelial pulse without
EGF or PAK5 drive. Compare MEK1 and ERK2 activation at fixed
phospho-VEGFR2 and varying SPRY4. Supply S259-cleared RAF1 from
the shared pool. Count held RAF1 once and two ATP per MEK1 activated.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cadm4 import marked
from runs.contributions.l12_pak5 import raf1, substrate, mek1, atp_c, adp_c, reaction
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SproutyControl(Component):
    source = (
        "Assume rapid effective RAF activation via unresolved PLC/PKC "
        "at a 1 U receptor midpoint as in FGF19 coupling. Borrow 1 T "
        "unit-stock binding and 2 T residence. Hold SPRY4-bound RAF "
        "inaccessible to activation and tagging. Reuse RAF1 dual MEK "
        "transfer scale and lump second ATP access into the first."
    )
    regulator: Stock = reads_amount(U)
    raf: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * regulator * raf, per_cycle=[move(1, raf, bound), spend(1, regulator)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, raf), form(1, regulator)])
    _active = raf * receptor / (1 * U + receptor)
    activate = cycle(rate=reaction.transfer * _active * target * atp,
                     per_cycle=[move(1, target, product), move(2, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "membrane_spry4", U)
held = cell.stock(cytosol, "spry4_raf1", U)
parts: tuple[Component, ...] = (
    SproutyControl(regulator=free, raf=raf1, bound=held, receptor=marked,
                   target=substrate, product=mek1, atp=atp_c, adp=adp_c),
    Access(pool=free).named("spry4_access"),
    synthesis(free, 0 * U / T, source="Optional endothelial SPRY4 supply."),
    degradation(free, 0.05 / T, source="Assume 20 T free membrane lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

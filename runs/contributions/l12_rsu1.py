"""Reactome R-HSA-430311. Cytosolic RSU1 binds PINCH1, not PINCH2.

PMC7909951, purified complexes and actin bundling experiments, supports
nanomolar association and masking of the PINCH1 actin-binding region
within IPP. Treat the occupied form as unable to crosslink, while still
retaining ILK and alpha-parvin. Compare accessible ACTB at fixed PINCH1
and ILK with variable RSU1. Do not change the LIMS2 assemblies.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l01_ipp import AdhesionBridges
from runs.contributions.l02_parvin import alpha
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PinchAssembly(Component):
    source = (
        "Assume 1:1 RSU1 binding accessible before and after IPP assembly "
        "but masked in a bridge. Choose a tight 0.05 U dissociation scale "
        "relative to a 1 U pulse without converting nM. Assume stable "
        "1:1:1 IPP over 4 T with rapid ILK encounter, matching LIMS2 "
        "parvin capture at unit ILK. Explicit ILK is a free pulse separate "
        "from the preassembled ILK-LIMS2 sets."
    )
    pinch: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ilk: Stock = reads_amount(U)
    parvin: Stock = reads_amount(U)
    ipp: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ipp, capacity=ceiling * ipp, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.05 / T, nonnegative=True)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    mask = cycle(rate=bind * regulator * pinch,
                 per_cycle=[spend(1, regulator), move(1, pinch, pair)])
    unmask = cycle(rate=release * pair, per_cycle=[form(1, regulator), move(1, pair, pinch)])
    recruit = cycle(rate=assemble * pinch * ilk * parvin,
                    per_cycle=[move(1, pinch, ipp), spend(1, ilk), spend(1, parvin)])
    recruit_masked = cycle(rate=assemble * pair * ilk * parvin,
                           per_cycle=[move(1, pair, blocked), spend(1, ilk), spend(1, parvin)])
    inhibit = cycle(rate=bind * regulator * ipp,
                    per_cycle=[spend(1, regulator), move(1, ipp, blocked)])
    restore = cycle(rate=release * blocked, per_cycle=[form(1, regulator), move(1, blocked, ipp)])


pinch, regulator, pair, ilk, ipp, blocked, bridged = (
    cell.stock(cytosol, name, U) for name in (
        "free_lims1", "free_rsu1", "rsu1_lims1", "free_ilk", "ilk_lims1_parva",
        "rsu1_ilk_lims1_parva", "ilk_lims1_parva_actb_pair",
    )
)
route = PinchAssembly(pinch=pinch, regulator=regulator, pair=pair, ilk=ilk,
                      parvin=alpha, ipp=ipp, blocked=blocked)
bridge = AdhesionBridges(mobile=ipp, polymer=filament, bridges=bridged).named("pinch1_bridge")
parts: tuple[Component, ...] = (route, bridge)
# Regulator + pair + blocked is fixed. Each bridge holds two ACTB units.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pinch, regulator, pair, ilk, ipp, blocked, bridged)}

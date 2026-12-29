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
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l10_exchange import atp_c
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
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ipp, capacity=ceiling * ipp, grant=proportional)
    # PMID 20005845, ILK pseudokinase structure. PMID 30367047, poor
    # actin bundling with impaired nucleotide binding in reconstituted
    # IPP. Use one Mg and one intact ATP per pocket. Take negligible
    # apo bridging as a limiting case and assume exchange on unmasked
    # complexes before bundling. Release MgATP before masking.
    # Borrow assembly and bridge release scales, with no hydrolysis.
    loaded_access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    unloading = parameter(0.25 / T, nonnegative=True)
    load = cycle(rate=loading * ipp * atp * magnesium,
                 per_cycle=[move(1, ipp, loaded), spend(1, atp), spend(1, magnesium)])
    unload = cycle(rate=unloading * loaded,
                   per_cycle=[move(1, loaded, ipp), form(1, atp), form(1, magnesium)])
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
loaded = cell.stock(cytosol, "mgatp_ilk_lims1_parva", U)
route = PinchAssembly(pinch=pinch, regulator=regulator, pair=pair, ilk=ilk,
                      parvin=alpha, ipp=ipp, blocked=blocked, loaded=loaded, atp=atp_c, magnesium=mg_in)
bridge = AdhesionBridges(mobile=loaded, polymer=filament, bridges=bridged).named("pinch1_bridge")
parts: tuple[Component, ...] = (route, bridge)
# Both loaded and bridged retain one ATP and one Mg per ILK.
# Regulator + pair + blocked is fixed. Each bridge holds two ACTB units.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pinch, regulator, pair, ilk, ipp, blocked, loaded, bridged)}

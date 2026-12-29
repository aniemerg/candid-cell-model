"""SPTB P11277. Supply erythroid 4.1R only in the red cell pulse.

Compare free ACTB polymer and adducin recruitment at fixed SPTA1/SPTB.
A bridged junction retains two of each spectrin chain and one polymer
unit until 4.1R release, with no extra draw from the filament pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_adducin import junction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpectrinBridge(SkaPairing):
    source = (
        "PMID 16060676, erythrocyte beta spectrin N-terminal actin and "
        "4.1R binding. Resolve one 4.1R per modeled SPTB:ACTB contact. "
        "Assume sequential occupancy, excluding cap capture while bridged "
        "as a one-site approximation. Hold lipid context fixed. Borrow "
        "1/(U T) association from adducin and assume intermediate 0.5/T "
        "release between uncapping and basal junction breakup."
    )


band41 = cell.stock(cytosol, "erythroid_epb41", U)
bridge = cell.stock(cytosol, "spectrin_actb_epb41", U)
parts: tuple[Component, ...] = (SpectrinBridge(first=junction, second=band41, pair=bridge),)
start: dict[Stock, Quantity] = {band41: 0 * U, bridge: 0 * U}

"""Supply cytosolic GAS8 instead of preloaded ciliary DRC4. Compare
DRC3 incorporation at equal ciliary DRC3 and variable train capacity.
Count one GAS8 allotment from waiting and train through free ciliary
pool, scaffold, intermediates and installed N-DRC. A loaded train
reserves one kinesin and slot also needed by DRC1:2 cargo.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_drc1 import NexinEntry, cilium, motor, slots, gas8, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gas8Entry(NexinEntry):
    source = (
        "PMID 26387594 human motile cilia support DRC4-dependent "
        "DRC3 localization. Retention already requires the scaffold. "
        "Transfer DRC4-GFP transport by IFT in Chlamydomonas (PMID "
        "24316207) to GAS8, with no DRC3 cotransport required. Use "
        "DRC1:2 loading and transit of 1 T each at unit inputs and "
        "one ATP equivalent per trip at fixed growth stage."
    )


waiting = cell.stock(cytosol, "preciliary_gas8", U)
loaded = cell.stock(cilium, "gas8_on_ift", U)
parts: tuple[Component, ...] = (
    Gas8Entry(cargo=waiting, kinesin=motor, slot=slots, loaded=loaded,
              delivered=gas8, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {waiting: 0 * U, loaded: 0 * U}

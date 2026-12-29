"""Q9H461 GO:0031625 IPI PMID 22575959 supports FZD8-ZNRF3
interaction. Resolve pre-ligand residence, without assigning an
FZD8-specific ubiquitin transfer or duplicating the effective LRP6
loss route. Compare WNT3 and WNT8A access and alternative FZD6
tagging at fixed R-spondin. Add one receptor and one ligase to
their respective inventories per contact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_wnt8a import fzd8
from runs.contributions.l09_znrf3 import active
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Fzd8Docking(InhibitorBinding):
    source = (
        "Assume surface pools coincide, a docked receptor cannot "
        "join the Wnt-LRP6 assembly and bound ZNRF3 is unavailable "
        "to other clients. Borrow FZD6 partner binding 1/(U T) "
        "and 0.5/T dissociation pending paralog-specific kinetics."
    )


held = cell.stock(cytosol, "surface_fzd8_znrf3", U)
parts: tuple[Component, ...] = (
    Fzd8Docking(inhibitor=active, partner=fzd8, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}

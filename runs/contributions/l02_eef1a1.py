"""GTP-dependent loss of EEF1A1 from the cytosolic face of lysosomes.

R-HSA-9626038 extrapolates rat lysosome work (PMID 20797626) to human
cells. Collapse dissociation and nucleotide capture into one exchange.
Each released factor holds one GTP, unavailable to eIF2 recycling. No
hydrolysis or inference about GTP-bound factor recognition by BPOZ2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_cyclase import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GfapDisplacement(Component):
    source = (
        "Assume reversible docking at one surface phospho-GFAP per soluble "
        "factor equivalent, with GTP displacement on the 1 T scale at 1 U "
        "donor. Reverse exchange restores both stocks. No affinity measured."
    )
    docked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    release = parameter(1 / (U * T), nonnegative=True)
    return_rate = parameter(0.2 / (U * T), nonnegative=True)
    displace = cycle(
        rate=release * nucleotide * docked,
        per_cycle=[move(1, docked, site), move(1, nucleotide, loaded)],
        publish_extent=True,
    )
    redock = cycle(
        rate=return_rate * loaded * site,
        per_cycle=[move(1, site, docked), move(1, loaded, nucleotide)],
        publish_extent=True,
    )


surface = cell.stock(lysosome, "surface_phosphogfap_eef1a1", U)
vacant = cell.stock(lysosome, "surface_phosphogfap", U)
loaded = cell.stock(cytosol, "eef1a1_gtp", U)
parts: tuple[Component, ...] = (
    GfapDisplacement(docked=surface, site=vacant, nucleotide=gtp, loaded=loaded),
)
# Supply a preassembled cohort only for a GFAP-positive comparison.
start: dict[Stock, Quantity] = {surface: 0 * U, vacant: 0 * U, loaded: 0 * U}

"""Compare KDSR demand for NADPH and CPT1 entry with and without
ER SPT at matched serine and palmitoyl-CoA. C16 plus C3 gives a C18
sphingoid precursor and CO2. One free CoA returns. N-acylation later
requires a second acyl donor, so keto production alone cannot ensure it.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kdsr import keto
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c, gas
from runs.contributions.l06_asct1 import serine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerinePalmitoylTransfer(Component):
    source = (
        "Human-GEM MAR00738 balance, RHEA:14762. Use C16-preferring "
        "human SPTLC1/SPTLC2/SPTSSA (PMID 19416851, 33558761). "
        "SPTLC3 is an alternative large subunit. Count assembled "
        "PLP-loaded sites facing cytosol, buffered H+, fixed permissive "
        "ORMDL state. Assume independent half scales 1 U, saturation "
        "turnover 1/T to keep entry below KDSR capacity at unit pools."
    )
    sites: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    condense = cycle(
        rate=turnover * sites * amino / (amino + 1 * U) * donor / (donor + 1 * U),
        per_cycle=[spend(1, amino), move(1, donor, free), form(1, base), form(1, carbon)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_sptlc1_sptlc2_sptssa_sites", U)
route = SerinePalmitoylTransfer(sites=active, amino=serine, donor=acyl_c, base=keto, free=coa, carbon=gas)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced complex assembly at 1 U sites."),
    degradation(active, 0.05 / T, source="Assume 20 T mean assembled site lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

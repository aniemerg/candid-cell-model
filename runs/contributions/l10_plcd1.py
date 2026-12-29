"""At equal calcium input, more PLCD1 competes with PLC-beta for
surface PI(4,5)P2, delivering one headgroup to the IP3 pool and one
lipid backbone to DGKA. Buffer water and protons. Calcium is read
as an activation signal with negligible sequestration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import pip2, ip3, dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeltaPhospholipase(Component):
    source = (
        "P51178 RHEA:33179. PMID 9359428 reports activation across "
        "0.1-10 micromolar calcium. Assume a hyperbolic response centered "
        "at geometric midpoint 1 micromolar, locally mapping 1 U of "
        "exchangeable calcium to that concentration. Borrow maximal "
        "cleavage scale from l05_bdkrb2, lump membrane recruitment."
    )
    enzyme: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * enzyme * substrate * ca / (midpoint + ca),
        per_cycle=[spend(1, substrate), form(1, backbone), form(1, head)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_competent_plcd1", U)
reaction = DeltaPhospholipase(enzyme=active, ca=calcium, substrate=pip2, backbone=dag, head=ip3)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced delivery at 1 U."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime as for surface PLC-beta."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

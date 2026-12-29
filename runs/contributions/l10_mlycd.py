"""At matched ACC2 escape to bulk, compare FASN output and NAA80
transfer with and without cytosolic MLYCD. C3 returns C2 plus CO2
while retaining the CoA moiety. Leave the CPT1-local pool separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_naa80 import donor
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l03_bbox1 import gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BulkMalonylDecarboxylation(Component):
    source = (
        "O95822 cytosolic fraction, MAR04105 RHEA:18782. Recombinant "
        "human forms PMID 15003260 apparent Km 330-520 micromolar. "
        "Use midpoint at assumed 100 micromolar/U as for ACC2 acetyl "
        "donor. Assume independent competent sites, buffered H+, 1/T "
        "at saturation. Measured 13-28 per second lacks T conversion."
    )
    sites: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    km = parameter(4.25 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(
        rate=turnover * sites * extender / (extender + km),
        per_cycle=[move(1, extender, acetyl), form(1, carbon)], publish_extent=True,
    )


active = cell.stock(cytosol, "cytosolic_mlycd_sites", U)
route = BulkMalonylDecarboxylation(sites=active, extender=malonyl, acetyl=donor, carbon=gas)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady 1 U sites. Hepatocyte 383000 copies/cell "
              "(PMID 35579278) do not distinguish compartment or active fraction."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime. Hepatocyte total half-lives 233 and "
                "283 h (PMID 29449567) lack hours/T mapping."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

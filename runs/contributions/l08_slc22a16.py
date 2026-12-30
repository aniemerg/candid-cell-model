"""Q86VW1 RHEA:35039. Human hCT2 spermidine uptake in cultured
cells (PMID 20037140), apparent Km 0.35 µM. Keep carnitine affinity
separate. Assume the finite bath volume is 1000 times the effective
cytosolic reference volume. At VPAT's 1 mM per internal U the same
amount in the bath then corresponds to 1 µM, giving Km 0.35 U.

Compare vesicular VPAT storage and proton displacement at equal
cytosolic synthesis. Include free external, free internal and stored
spermidine, plus inputs from synthesis and polyamine recycling.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l11_putrescine import spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpermidineEntry(Component):
    source = (
        "Assume a dilute intracellular start and permissive inward "
        "drive over the uptake pulse. No inferred counterion, reverse "
        "kinetics or conversion of cell-normalized Vmax to turnover. "
        "Assume 1/T maximal turnover as for the surface vitamin cohort."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(0.35 * U, within=(0.001, 1000))
    uptake = flow(source=external, target=internal, rate=maximum * carrier * external / (km + external),
                  publish_total=True)


carrier = cell.stock(cytosol, "surface_slc22a16", U)
bath = cell.stock(cytosol, "outside_spermidine", U)
route = SpermidineEntry(carrier=carrier, external=bath, internal=spermidine)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Only a pulse of existing carrier in compatible cells."),
    degradation(carrier, 0.1 / T, source="Borrow the illustrative 10 T surface carrier lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_slc22a16_carrier_access"),
)

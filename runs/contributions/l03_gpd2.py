"""P43304 RHEA:18977 PMID 9070847, NCBI Gene 2820. IMS-facing
inner membrane FAD-GPD2 uses the respiratory membrane convention.
Assume fast outer membrane exchange with cytosolic C3 pools. Keep
bound FAD and buffer calcium. Together with GPD1 reduction, each
round regenerates DHAP and reduces one Q per cytosolic NADH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l10_fbp2 import dhap
from runs.contributions.l10_respiration import ubiquinone, ubiquinol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneGPD2(Component):
    source = (
        "R-HSA-188467. Interpret FAD and FADH2 as two states of "
        "the same enzyme. Equal half-turns at 2/T give the former "
        "1/T mean cycle scale at unit Q and G3P. No proton pumping."
    )
    reduced: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    k = parameter(2 / (U * T), nonnegative=True)
    oxidize = cycle(rate=k * enzyme * substrate,
                    per_cycle=[move(1, substrate, product), move(1, enzyme, reduced)],
                    publish_extent=True)
    transfer = cycle(rate=k * reduced * q,
                     per_cycle=[move(1, reduced, enzyme), move(1, q, qh2)],
                     publish_extent=True)


active = cell.stock(matrix, "active_fad_gpd2", U)
reduced = cell.stock(matrix, "fadh2_gpd2", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("oxidized_gpd2_access"),
    MembraneGPD2(reduced=reduced, enzyme=active, substrate=glycerol3p, product=dhap, q=ubiquinone, qh2=ubiquinol),
    synthesis(active, 0.05 * U / T, source="Balance unit holoenzyme assumption."),
    degradation(active, 0.05 / T, source="Assume 20 T free lifetime. Protect reduced intermediate."),
)
# Niu PMID 35579278 EV2 Tab3 row 4330, 182000 copies/hepatocyte
# median n=3, total across forms. Unknown active fraction, ploidy
# and copies/U. Compare normalized activity via complex III extent.
start: dict[Stock, Quantity] = {active: 1 * U}
# At low Q, DHAP can still return to GPD1 once per oxidized
# enzyme. Oxidation minus transfer extent equals the increase
# in reduced centers. Neither half-turn liberates matrix FAD.
start[reduced] = 0 * U

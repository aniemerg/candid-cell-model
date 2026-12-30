"""Share one PGM2 capacity between nucleotide and glycogen turnover.

R03 Q96G03 IDA 610573/610578. PMID 17804405 (human erythrocyte
purification and recombinant protein) reports over tenfold higher
catalytic efficiency with ribose 1-phosphate than glucose 1-phosphate.
Use an illustrative 12-fold slope ratio at low substrate. Assume equal
effective volumes, rapid anomer exchange and primed Mg-bound enzyme.

Compare the same G1P input with and without PNP-derived R1P. Follow
G6P delivery to glycolysis and R5P turnover by RPIA. Each direction
preserves both the corresponding sugar and its single phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_pnp import ribose
from runs.contributions.l05_adprm import r5p
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_agl import g6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MutasePartition(Component):
    source = (
        "Assume one shared pocket, unit U saturation scale, 1/T pentose "
        "turnover and tenfold terminal phosphate preference for both "
        "pairs as a replaceable directional bias. Allow PNP and RPIA "
        "one additional pool per T alongside PGM2 at unit activity."
    )
    enzyme: Stock = reads_amount(U)
    r1: Stock = reads_amount(U)
    r5: Stock = reads_amount(U)
    g1: Stock = reads_amount(U)
    g6: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    r1_access = share(r1, capacity=ceiling * r1, grant=proportional)
    r5_access = share(r5, capacity=ceiling * r5, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    glucose_weight = parameter(1 / 12, nonnegative=True)
    reverse_r = parameter(0.1, nonnegative=True)
    reverse_g = parameter(0.1, nonnegative=True)
    _scale = turnover * enzyme / (1 * U + r1 + r5 + g1 + g6)
    pentose = flow(source=r1, target=r5, rate=_scale * r1, publish_total=True)
    salvage = flow(source=r5, target=r1, rate=_scale * reverse_r * r5, publish_total=True)
    hexose = flow(source=g1, target=g6, rate=_scale * glucose_weight * g1, publish_total=True)
    back = flow(source=g6, target=g1, rate=_scale * glucose_weight * reverse_g * g6, publish_total=True)


active = cell.stock(cytosol, "active_pgm2", U)
partition = MutasePartition(enzyme=active, r1=ribose, r5=r5p, g1=g1p, g6=g6p)
# Newly supplied PGM2 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_pgm2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as pgm2_location
from runs.nuclear_inventory import cell as pgm2_inventory
from runs.contributions.l09_turnover import Access as pgm2_access
pgm2_unloaded = pgm2_inventory.stock(pgm2_location, "pgm2_unloaded", U)
pgm2_retirement = 0.05 / T

supply = synthesis(pgm2_unloaded, 0.05 * U / T, source="Assume steady primed supply at 1 U.")
loss = degradation(pgm2_unloaded, pgm2_retirement, source="Assume 20 T lifetime slower than pentose turnover.")
parts: tuple[Component, ...] = (partition, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
start[pgm2_unloaded] = 0 * U
parts = (*parts,
    pgm2_access(pool=pgm2_unloaded).named("bl_pgm2_unloaded_access"),
    pgm2_access(pool=active).named("bl_pgm2_competent_access"),
)

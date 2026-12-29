"""P36871 isoform 1, RHEA:23536. Cytosolic phosphoglucomutase.

PMID 25288802 human PGM1, apparent alpha-glucose 1-phosphate Km
80 µM (UniProt). Assume rapid anomer exchange and 100 µM/U locally,
giving 0.8 U effective midpoint. Count only Mg-bound, Ser117-primed
enzyme. The glucose 1,6-bisphosphate intermediate is retained over
a full catalytic cycle so no additional ATP or net Pi is exchanged.
G1P released by glycogen breakdown and GALT feeds GPI and G6PD.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_agl import g6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucosePhosphomutation(Component):
    source = (
        "Assume equal binding scales and 1/T forward turnover. "
        "Keep the 10:1 G6P/G1P equilibrium of PGM2 and PMM1, "
        "avoiding inconsistent isolated equilibrium ratios."
    )
    enzyme: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    reverse = parameter(0.1, nonnegative=True)
    _scale = turnover * enzyme / (0.8 * U + one + six)
    forward = flow(source=one, target=six, rate=_scale * one, publish_total=True)
    back = flow(source=six, target=one, rate=_scale * reverse * six, publish_total=True)


active = cell.stock(cytosol, "active_pgm1", U)
shift = GlucosePhosphomutation(enzyme=active, one=g1p, six=g6p)
parts: tuple[Component, ...] = (
    shift,
    synthesis(active, 0.05 * U / T, source="Assume balanced delivery of 1 U primed enzyme."),
    degradation(active, 0.05 / T, source="Borrow PGM2 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

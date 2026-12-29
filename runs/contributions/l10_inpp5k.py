"""Conditional SKIP recruitment in an insulin-responsive membrane.

Supply recruitable enzyme and compare ARAP2 docking and eIF4B signaling
at matched surface PI3K input. Each hydrolysis keeps one lipid and
releases the 5-phosphate. Do not merge surface PI(3,4)P2 with the
late endosome or assume direct action on GLUT4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l06_insr import active as insr
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SkipPartition(Component):
    source = (
        "Q9BT40 PMID 10753883 apparent lipid Km 180 micromolar "
        "PI(4,5)P2 and 1.15 mM PI(3,4,5)P3. Borrow the ratio at "
        "1 U PI(4,5)P2 midpoint, without transferring to soluble IP3. "
        "PMID 22247557 mouse myoblast insulin response motivates a "
        "human recruitment hypothesis. Use active receptor as proxy "
        "with 0.25 U midpoint. Assume 1/T turnover, excess water "
        "and negligible sequestration during rapid recruitment."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _surface = enzyme * signal / (0.25 * U + signal)
    _scale = turnover * _surface / (1 * U + bis + (180 / 1150) * tri)
    direct = cycle(rate=_scale * bis,
                   per_cycle=[move(1, bis, four), form(1, pi)], publish_extent=True)
    clear = cycle(rate=_scale * (180 / 1150) * tri,
                  per_cycle=[move(1, tri, pair), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "recruitable_inpp5k", U)
pair = cell.stock(cytosol, "surface_pi34p2", U)
reaction = SkipPartition(enzyme=active, signal=insr, bis=pip2, tri=pip3,
                         four=pm_pi4p, pair=pair, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction, Access(pool=pip3).named("surface_pi345p3_access"),
    synthesis(active, 0 * U / T, source="Optional recruitment-competent cohort."),
    degradation(active, 0.05 / T, source="Borrow illustrative INPP5A lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, pair: 0 * U}

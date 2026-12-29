"""For an optional PTPRQ-positive surface patch, more enzyme reduces
PIP3 available to ARAP2 while restoring PLC substrate. Unlike INPP5K
removal at position 5, keep both 4 and 5 phosphates. The lipid
backbone persists and one phosphate is recovered per event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceThreePhosphatase(Component):
    source = (
        "Q9UMZ3 RHEA:25017 assigns the 3-position product. PMID 23897475 "
        "reports preference for PIP3 in kinetic assays. Restrict to this "
        "substrate and assume access to a common inner leaflet, without "
        "assuming native coexpression with TEK. Buffer water. Use unit "
        "midpoint and 1/T ceiling for half turnover at unit pools."
    )
    receptor: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=activity * receptor * tri / (tri + 1 * U),
        per_cycle=[move(1, tri, bis), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_active_ptprq", U)
route = SurfaceThreePhosphatase(receptor=active, tri=pip3, bis=pip2, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional surface cohort only."),
    degradation(active, 0.1 / T, source="Borrow surface PLC lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

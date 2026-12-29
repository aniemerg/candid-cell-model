"""Human ClC-2, P51788 RHEA:29823. PMC4692487 whole-cell and
inside-out recordings support intracellular anion occupancy facilitating
hyperpolarization-dependent opening. Reduce this to a two-state gate
at fixed negative Vm. No proton cotransport. Compare chloride available
to SLC6A14 with and without the channel at fixed total chloride.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChlorideGate(Component):
    source = (
        "Assume equal volumes, exp(-F Vm/RT)=4 and effective multi-ion "
        "activation at 1 U intracellular Cl. Illustrative opening limit "
        "1/T, closure 0.3/T and permeability 0.1/(U T)."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    bias = parameter(4, within=(1, 100))
    activation = parameter(1 / T, nonnegative=True)
    closing = parameter(0.3 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _occupied = inside * inside
    opening = flow(source=closed, target=opened,
                   rate=activation * closed * _occupied / (1 * U * U + _occupied))
    closure = flow(source=opened, target=closed, rate=closing * opened)
    _drive = bias * inside
    exit_cl = flow(source=inside, target=bath,
                   rate=permeability * opened * downhill.of(_drive, bath), publish_total=True)
    entry_cl = flow(source=bath, target=inside,
                    rate=permeability * opened * downhill.of(bath, _drive), publish_total=True)


closed = cell.stock(cytosol, "surface_clcn2_closed", U)
opened = cell.stock(cytosol, "surface_clcn2_open", U)
gate = ChlorideGate(closed=closed, opened=opened, inside=chloride_in, bath=chloride_out)
parts: tuple[Component, ...] = (
    gate,
    Access(pool=closed).named("closed_clcn2_access"),
    Access(pool=opened).named("open_clcn2_access"),
    synthesis(closed, 0.01 * U / T, source="Assume delivery maintaining 1 U total surface ClC-2."),
    degradation(closed, 0.01 / T, source="Assume 100 T mean residence."),
    degradation(opened, 0.01 / T, source="Assume same loss for open channels."),
)
start: dict[Stock, Quantity] = {closed: 1 * U, opened: 0 * U}

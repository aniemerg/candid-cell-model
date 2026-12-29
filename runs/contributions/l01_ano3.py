"""Compare ATP11A and ATP8B2 demand at matched leaflet inventories
and variable calcium. Count each lipid across both leaflets and include
ORP transfer for PS. No ion movement or ATP debit for passive scrambling.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_atp8b2 import inner, outer
from runs.contributions.l05_orp6 import pm_ps
from runs.contributions.l11_atp11a import outer_ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Tmem16cScrambling(Component):
    source = (
        "Q9BYT9 RHEA:38571 PC. PMC3650369 lipid transport and PMID "
        "36295764 human isoforms 1 and 3 support scrambling, the latter "
        "observing PS exposure without detectable ion flux. Model an "
        "isoform 1 pulse with equal accessible leaflet areas. Assume "
        "symmetric dilute transport at 1/T per unit active carrier, "
        "1 U Ca half response and 2/T PC access alongside active pumps."
    )
    enzyme: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    pc_in: Stock = reads_amount(U)
    pc_out: Stock = reads_amount(U)
    ps_in: Stock = reads_amount(U)
    ps_out: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    exchange = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    internal = share(pc_in, capacity=ceiling * pc_in, grant=proportional)
    external = share(pc_out, capacity=ceiling * pc_out, grant=proportional)
    _rate = exchange * enzyme * ca / (ca + half)
    expose_pc = flow(source=pc_in, target=pc_out, rate=_rate * pc_in, publish_total=True)
    return_pc = flow(source=pc_out, target=pc_in, rate=_rate * pc_out)
    expose_ps = flow(source=ps_in, target=ps_out, rate=_rate * ps_in, publish_total=True)
    return_ps = flow(source=ps_out, target=ps_in, rate=_rate * ps_out)


active = cell.stock(cytosol, "surface_ano3_isoform1", U)
parts: tuple[Component, ...] = (
    Tmem16cScrambling(enzyme=active, ca=calcium, pc_in=inner, pc_out=outer,
                      ps_in=pm_ps, ps_out=outer_ps),
    synthesis(active, 0 * U / T, source="Optional mature surface pulse."),
    degradation(active, 0.1 / T, source="Borrow surface ATP8B2 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

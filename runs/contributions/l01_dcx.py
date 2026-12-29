"""Optional developing neuron. Compare equal DCX and undecorated
tracks at different CDK5:p35 supply. Follow MAP7D2 access and count
DCX across free, bound, phosphorylated and l09_klhl15 disposal states.
The phosphate remains on released DCX for this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_mark1 import bare
from runs.contributions.l09_klhl15 import start as clients
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DoublecortinRelease(Component):
    source = (
        "PMID 14741103, S297 in study numbering, reduced binding in vitro "
        "and displacement in cultured neurons. CDK5 catalyzes, p35 activates. "
        "Assume accessible lattice patches exclude other MAPs while occupied, "
        "only free unmodified input enters KLHL15 during this short pulse "
        "and phosphorylated rebinding is negligible. Borrow l07_mark1 unit "
        "encounter, 2 T residence and 1 T transfer at unit kinase and ATP."
    )
    free: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    attach = cycle(rate=bind * free * track, per_cycle=[move(1, track, occupied), spend(1, free)])
    detach = cycle(rate=off * occupied, per_cycle=[move(1, occupied, track), form(1, free)])
    modify = cycle(rate=activity * kinase * occupied * atp,
                   per_cycle=[move(1, occupied, track), form(1, released), move(1, atp, adp)],
                   publish_extent=True)


free = next(s for s in clients if s == cell.stock(cytosol, "eligible_dcx", U))
occupied = cell.stock(cytosol, "lattice_dcx", U)
released = cell.stock(cytosol, "released_phospho_dcx", U)
kinase = cell.stock(cytosol, "active_cdk5_p35", U)
parts: tuple[Component, ...] = (
    DoublecortinRelease(free=free, track=bare, occupied=occupied, kinase=kinase,
                        released=released, atp=atp_c, adp=adp_c),
    synthesis(kinase, 0 * U / T, source="Optional neuronal supply of assembled CDK5:p35."),
    degradation(kinase, 0.1 / T, source="Borrow l07_mark1 active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (occupied, released, kinase)}

"""Q6ZQR2, PMID 36191189. doi:10.1038/s41467-023-37868-0 reports
16 nm periodicity and defective B-tubule stability in Tetrahymena.
Transfer that geometry to an optional human labile outer-junction
cohort. Six effective CFAP77 positions per 96 nm. Preload this cohort
instead of stable growth positions. An A segment is already present.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_outer_doublet import complete, cargo, slots, vacant
from runs.contributions.l08_dynein2 import cilium
from runs.nuclear_inventory import cell


class JunctionRetention(Component):
    source = (
        "Borrow l01_outer_doublet B-tubule rate and budget. Assume "
        "unretained B material returns locally in 2 T, competing with "
        "1 T stabilization at six supplied units. Preserve the A tubule "
        "on failure. Hold incorporated CFAP77 through inner junction "
        "maturation and subsequent decoration."
    )
    a: Stock = reads_amount(U)
    unstable: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    tubulin: Stock = reads_amount(U)
    doublet: Stock = reads_amount(U)
    ruler: Stock = reads_amount(U)
    arms: Stock = reads_amount(U)
    growth = parameter(0.5 / (U * T), nonnegative=True)
    loss = parameter(0.5 / T, nonnegative=True)
    insertion = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    choice = share(unstable, capacity=limit * unstable, grant=proportional)
    add = cycle(rate=growth * a * tubulin,
                per_cycle=[move(1, a, unstable), spend(10 / 13, tubulin)])
    shed = cycle(rate=loss * unstable,
                 per_cycle=[move(1, unstable, a), form(10 / 13, tubulin)])
    stabilize = cycle(rate=insertion * unstable * protein / 6,
                      per_cycle=[move(1, unstable, doublet), spend(6, protein),
                                 form(1, ruler), form(4, arms)], publish_extent=True)


a = cell.stock(cilium, "outer_junction_labile_a_segment", U)
unstable = cell.stock(cilium, "unsecured_ab_segment", U)
protein = cell.stock(cilium, "available_cfap77", U)
parts: tuple[Component, ...] = (
    JunctionRetention(a=a, unstable=unstable, protein=protein, tubulin=cargo,
                      doublet=complete, ruler=slots, arms=vacant),
)
# Vary CFAP77 at matched A segments and delivered tubulin. Follow outer
# arm docking. Each unsecured or retained addition holds 10/13 tubulin U.
start: dict[Stock, Quantity] = {a: 0 * U, unstable: 0 * U, protein: 0 * U}

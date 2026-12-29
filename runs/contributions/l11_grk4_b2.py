"""Compare PLC coupling and occupied marked receptor at matched
bradykinin input and varying GRK4 alpha. Unliganded marked B2
retains two phosphates but no kinin. Capture adds one kinin and
enters the same marked state and reset as GRK6.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cpm import free, ligand
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_grk4 import active
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_grk6_b2 import marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalB2Marking(Component):
    source = (
        "OmniPath P32298-P30411 PMID 11517230 HEK293T GRK4 alpha "
        "association with increased basal B2 phosphorylation. Model "
        "an effective cellular route without claiming isolated enzyme "
        "specificity. Assume two clustered marks suffice to uncouple "
        "PLC on subsequent agonist binding, unchanged CPM-route ligand "
        "encounter and GRK6 cluster formation and reset kinetics. "
        "Assume two unit encounters/T access and buffered water."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sites = share(receptor, capacity=limit * receptor, grant=proportional)
    choice = share(primed, capacity=limit * primed, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * receptor * atp,
                 per_cycle=[move(1, receptor, primed), move(2, atp, adp)])
    reset = cycle(rate=removal * primed,
                  per_cycle=[move(1, primed, receptor), form(2, pi)])
    bind = cycle(rate=capture * primed * agonist,
                 per_cycle=[move(1, primed, occupied), spend(1, agonist)], publish_extent=True)


primed = cell.stock(cytosol, "unliganded_bdkrb2_clustered_phosphates", U)
parts: tuple[Component, ...] = (
    BasalB2Marking(kinase=active, receptor=free, primed=primed, agonist=ligand,
                   occupied=marked, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {primed: 0 * U}

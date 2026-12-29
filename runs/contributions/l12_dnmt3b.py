"""Q9UBC3 GO:0003886 RHEA:13681. doi:10.1038/nature14176,
mouse stem cell profiling links DNMT3B gene-body methylation to
H3K36me3. Assume l07_kdm4a's recruited reader is catalytically
competent. Model one initial methyl transfer per unmodified dyad.
Allow the existing DNMT1 reaction to complete the second strand.
This separates the two donors without claiming obligatory handoff.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l07_dnmt1 import hemi
from runs.contributions.l07_kdm4a import b, bound_b
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class InitialMethylation(Component):
    source = (
        "Assume recruited enzyme can access the added dyads. Borrow "
        "l07_dnmt1 effective first-transfer kinetics, with choice of "
        "strand absorbed in the rate. Allow recruitment and loss of "
        "free reader at up to twice its amount per T."
    )
    free: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    once: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * active * empty * donor,
                 per_cycle=[move(1, empty, once), move(1, donor, spent)], publish_extent=True)


empty = cell.stock(nucleus, "unmodified_cpg_dyads", U)
initial = InitialMethylation(free=b, active=bound_b, empty=empty, once=hemi, donor=sam, spent=sah)
supply = synthesis(b, 0.05 * U / T, source="Supply initially balances the free reader.")
loss = degradation(b, 0.05 / T, source="Assume 20 T free lifetime and protection while bound.")
parts: tuple[Component, ...] = (initial, supply, loss)
# Add unmodified dyads with a K36me3 pulse to follow donor competition.
start: dict[Stock, Quantity] = {empty: 0 * U}

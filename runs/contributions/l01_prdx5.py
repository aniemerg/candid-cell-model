"""Cytosolic PRDX5 competes with PRDX1 for peroxide and thioredoxin.

The initial reduced pool can absorb a pulse before TXNRD1 resupplies
thioredoxin. Capture minus recycling counts disulfide retained plus lost.
Water is implicit. Mitochondrial PRDX5 is outside this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l05_txnrd1 import reduced, oxidized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PeroxiredoxinFive(Component):
    source = (
        "P30044 row 232176 IDA. PMID 17892856 pre-steady-state human "
        "PRDX5, peroxide oxidation ~10^5 M^-1 s^-1 and intramolecular "
        "disulfide followed by reduction. Lump oxidation and resolution. "
        "Substitute cytosolic thioredoxin for the measured mitochondrial "
        "partner. Synthetic equal 1/T rates at unit substrates for a "
        "visible recycling delay, no calibration of U or T."
    )
    active: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    active_access = share(active, capacity=ceiling * active, grant=proportional)
    oxidized_access = share(disulfide, capacity=ceiling * disulfide, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    repair = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=capture * active * peroxide,
                    per_cycle=[spend(1, active), spend(1, peroxide), form(1, disulfide)],
                    publish_extent=True)
    recycle = cycle(rate=repair * disulfide * donor,
                    per_cycle=[spend(1, disulfide), spend(1, donor), form(1, active), form(1, acceptor)],
                    publish_extent=True)


active = cell.stock(cytosol, "prdx5_reduced", U)
disulfide = cell.stock(cytosol, "prdx5_disulfide", U)
redox = PeroxiredoxinFive(active=active, disulfide=disulfide, peroxide=cytosolic,
                         donor=reduced, acceptor=oxidized)
supply = synthesis(active, 0.01 * U / T, source="Assume arrival in reduced state balancing 0.2 U total.")
loss = degradation(active, 0.05 / T, source="Assume state-independent 20 T lifetime.")
oxidized_loss = degradation(disulfide, 0.05 / T, source="Same retirement rate in disulfide state.")
parts: tuple[Component, ...] = (redox, supply, loss, oxidized_loss)
start: dict[Stock, Quantity] = {active: 0.2 * U, disulfide: 0 * U}

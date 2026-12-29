"""CPX-26558, human Pat1b associations in PMC2937563. Borrow
the direction of Pat1-dependent RNA stabilization on Lsm1-7
from PMID 31690658. Assume a twofold effective capture advantage
over free ring, followed by PATL1 exchange for DCP1A. Restrict
to the same shortened ALDH2 cohort as l04_aldh2_decap. Count one
capped body with its 12 tail residues until DCP2. Compare PATL1
input for ring diversion from H2A and XRN1 entry. Preserve ring
through cap loss. No additional deadenylation or hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_aldh2_decap as route
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PatlHandoff(Component):
    source = "Assume 1 T DCP1A recruitment at unit input as for free LSM-loaded ALDH2."
    ring: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    patl1: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=(1 - route.reverse.route.fraction) * capture * ring * message,
                 per_cycle=[move(1, message, occupied), spend(1, ring)])
    handoff = cycle(rate=transfer * occupied * adaptor,
                    per_cycle=[move(1, occupied, docked), spend(1, adaptor), form(1, patl1)],
                    publish_extent=True)


free, paired, occupied = (
    cell.stock(cytosol, key, U) for key in ("free_patl1", "patl1_lsm1_7", "patl1_lsm_aldh2")
)
parts: tuple[Component, ...] = (
    # Borrow cap-partner rates 2/(U T) and 0.5/T. One PATL1 per intact ring.
    CapPartner(cap=route.decay.lsm, partner=free, occupied=paired).named("patl1_ring"),
    Access(pool=paired).named("patl1_ring_access"),
    PatlHandoff(ring=paired, message=route.tr.aldh2_inactive, occupied=occupied, patl1=free,
                adaptor=route.bridge.dcp1a, docked=route.docked),
)
start: dict[Stock, Quantity] = {free: 0 * U, paired: 0 * U, occupied: 0 * U}

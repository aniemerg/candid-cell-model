"""Q9H3R5. Resolve CENP-H availability before CENP-M capture.

Human HIKM reconstitution PMID 25006165 and human CCAN structure
doi:10.1038/s41421-022-00439-6 support the H/K pair and contacts
with I and M. PMC8245036 supports T/W pairing. Reserve one H/K,
one I and one T/W together as a supply set for l07_cenpm. This is
bookkeeping, without assuming stable HIK-TW before M recruitment.

Compare equal free K, I and T/W with varying H at zero initial sets
during renewal. Count H in free, HK, reserved, occupied and presented
forms. Each occupied position adds one extra MIS12 docking opportunity
at mitotic presentation. No new CENP-A positions or GTP requirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_cenpm import partners
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CenpHK(BAF45Binding):
    source = "Assume 1/(U T) heterodimer association and 2 T dwell over a closed assembly pulse."


class CenpReservation(Component):
    source = "Borrow 1/(U² T) recruitment from CENP-M capture and allow release on the HK timescale."
    hk: Stock = reads_amount(U)
    i: Stock = reads_amount(U)
    tw: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    reserve = cycle(rate=k * hk * i * tw,
                    per_cycle=[spend(1, hk), spend(1, i), spend(1, tw), form(1, ready)])
    release = cycle(rate=off * ready,
                    per_cycle=[form(1, hk), form(1, i), form(1, tw), spend(1, ready)])


h, k, i, hk, tw = states = tuple(cell.stock(nucleus, "free_cenp" + key, U)
                                 for key in ("h", "k", "i", "_hk", "_tw"))
parts: tuple[Component, ...] = (
    CenpHK(scaffold=h, partner=k, assembled=hk),
    CenpReservation(hk=hk, i=i, tw=tw, ready=partners),
    RemodelerAccess(pool=hk).named("cenp_hk_access"),
    RemodelerAccess(pool=partners).named("cenp_hik_tw_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

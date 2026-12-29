"""Count a separate pulse of large-subunit precursors with both sites open.
RPL10A sequestration relieves autorepression. Incorporated 5S particles
are unavailable to MDM2. Count one of each protein through GTPBP4 exit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_rpl5 import rnp
from runs.contributions.l06_gtpbp4 import particle
from runs.contributions.l06_rpl10a import nuclear
from runs.nuclear_inventory import cell, nucleus


class LargeSubunitCompletion(Component):
    source = (
        "PDB 9QET human pre-60S state 1B resolves P62906 and P62913 "
        "on the same particle. Assume a precursor cohort awaiting uL1 "
        "and intact 5S RNP in either order. No direct protein contact "
        "or cooperative binding assumed. Borrow l05_rpl5 1/(U T) capture "
        "for both independent sites. Other processing implicit."
    )
    precursor: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    five_s: Stock = reads_amount(U)
    with_ul1: Stock = reads_amount(U)
    with_rnp: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    add_ul1 = cycle(rate=capture * precursor * protein,
                    per_cycle=[move(1, precursor, with_ul1), spend(1, protein)])
    add_rnp = cycle(rate=capture * precursor * five_s,
                    per_cycle=[move(1, precursor, with_rnp), spend(1, five_s)])
    finish_ul1 = cycle(rate=capture * with_rnp * protein,
                       per_cycle=[move(1, with_rnp, complete), spend(1, protein)], publish_extent=True)
    finish_rnp = cycle(rate=capture * with_ul1 * five_s,
                       per_cycle=[move(1, with_ul1, complete), spend(1, five_s)], publish_extent=True)


from runs.contributions.l09_turnover import Access

open_sites, with_ul1, with_rnp = (
    cell.stock(nucleus, name, U) for name in (
        "pre60s_missing_ul1_5s", "pre60s_ul1_waiting_5s", "pre60s_5s_waiting_ul1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=open_sites).named("ul1_5s_site_access"),
    LargeSubunitCompletion(precursor=open_sites, protein=nuclear, five_s=rnp,
                           with_ul1=with_ul1, with_rnp=with_rnp, complete=particle),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (open_sites, with_ul1, with_rnp)}

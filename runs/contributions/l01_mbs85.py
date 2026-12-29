"""ROCK-sensitive MBS85 competes with MYPT1 for PP1 delta.

PMID 11399775 supports PP1delta binding and an inhibitory motif.
PMC4214658 reports MBS85 at 16 ± 3% of MYPT1 and 28 ± 3% basal
Thr560 occupancy in mouse bladder smooth muscle. Use these as context,
without mapping tissue abundance to human U or assuming stimulation.
Transfer the ROCK family modification to ROCK2. Select the same PP1
delta pool as the smooth MYPT1 comparison. Only free MBS85 enters
the independent AMPK Ser452 pathway over this interval.

At fixed MBS85 compare light-chain reset and PP1 partition with and
without Thr560 transfer. Each active or inhibited complex carries one
PP1 and one MBS85. Reset the latter mark before subunit release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l02_mypt1 import MyosinTargeting, modified, plain
from runs.contributions.l09_pp1 import released
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ppp1r12c import free
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MBS85Block(Component):
    source = (
        "Borrow MYPT1 assembly and light-chain rates. Assume complete "
        "inhibition, implicit phosphatase recovery over 4 T, CRMP2 dilute "
        "ROCK2 transfer scale and two uses per T of competing states."
    )
    rock: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(regulator, capacity=limit * regulator, grant=proportional)
    assembled = share(active, capacity=limit * active, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    block = cycle(rate=transfer * rock * rho * active * atp / (1 * U + rho),
                  per_cycle=[move(1, active, inhibited), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=recovery * inhibited,
                    per_cycle=[move(1, inhibited, active), form(1, pi)])


active = cell.stock(cytosol, "mbs85_pp1", U)
inhibited = cell.stock(cytosol, "mbs85_pthr560_pp1", U)
parts: tuple[Component, ...] = (
    MyosinTargeting(regulator=free, catalytic=released, active=active,
                    modified=modified, plain=plain, pi=phosphate_c).named("mbs85_targeting"),
    MBS85Block(rock=kinase, rho=signal, regulator=free, active=active, inhibited=inhibited,
               atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U, inhibited: 0 * U}

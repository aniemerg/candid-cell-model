"""Cis-Golgi matrix and COG tether arriving COPI-positive ERGIC carriers.

With a GM130:GRASP65 pulse compare proCTSZ arrival in the Golgi, free COG
sites left for retrograde vesicles and matrix left for COPII carriers and
AKAP450. Each tethered carrier holds one matrix pair and one COG site and
returns both on escape or fusion. The untethered l12_ergic_motor fusion
stays available, so without matrix nothing changes. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lman1 import golgi
from runs.contributions.l11_bet1 import complete
from runs.contributions.l11_cog import cog
from runs.contributions.l11_proctsc_tether import matrix
from runs.contributions.l12_ergic_motor import arrived
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CisCarrierTether(Component):
    source = (
        "R-HSA-6809006. PMID 9150144 p115 binds GM130, PMID 11306556 "
        "Rab1B binds GM130, PMID 10679020 blocking the GM130 N terminus "
        "in interphase cells releases p115 from Golgi membranes, which "
        "motivates keeping an untethered route. Giantin on the carrier "
        "binds p115. Count the acceptor side: one GM130:GRASP65 pair from "
        "l11_proctsc_tether and one COG site from l11_cog per carrier, "
        "effective capacities, not octamer or golgin copy numbers. "
        "Carrier giantin, p115 and Rab1 assumed permissive and not "
        "counted. The Golgi giantin sites of l11_acbd3 are not drawn. "
        "Borrow the COPII p115 docking 1/(U² T) and the matrix 0.5/T "
        "escape. Assume tethered carriers pair with BET1 sets three "
        "times faster than the l12_ergic_motor 1.6/(U T), after "
        "Shorter et al. 2002 J Cell Biol 157:45 on p115-assisted "
        "SNARE assembly, fold not measured here. SNARE sets are read "
        "as in the untethered route. ARCN1 and the other coat, motor "
        "and ankyrin roles of the event stay with l11_copi and "
        "l12_ergic_motor, which release them before arrival. "
        "PMID 35579278 and PMID 29449567 ARCN1 values are whole-cell "
        "and set nothing here."
    )
    carrier: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    fusion = parameter(4.8 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * carrier * matrix * sites,
                 per_cycle=[move(1, carrier, tethered), spend(1, matrix), spend(1, sites)],
                 publish_extent=True)
    unbind = cycle(rate=escape * tethered,
                   per_cycle=[move(1, tethered, carrier), form(1, matrix), form(1, sites)])
    fuse = cycle(rate=fusion * tethered * snare,
                 per_cycle=[move(1, tethered, destination), form(1, matrix), form(1, sites)],
                 publish_extent=True)


tethered = cell.stock(cytosol, "cis_tethered_proctsz_gm130_grasp65_cog", U)
parts: tuple[Component, ...] = (
    CisCarrierTether(carrier=arrived, matrix=matrix, sites=cog, tethered=tethered,
                     snare=complete, destination=golgi).named("l11b_copi_cis_tether"),
)
start: dict[Stock, Quantity] = {tethered: 0 * U}

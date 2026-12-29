"""Reactome 99 R-HSA-8849353, doi:10.1038/ncb891. Model the
Rab6A-Bicaudal-D branch with preassembled BICD2-dynein-dynactin.
Select a retrieval-competent subset of l11_copii cargo by turning on
recognition. Encounter occurs before carrier commitment, leaving
l11_ric1 generic transport for other Rab6A patches. No COPI debit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import golgi, er
from runs.contributions.l11_dynactin import active
from runs.contributions.l11_ric1 import mobile, delivered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetrogradeCarrier(Component):
    source = (
        "Assume one cargo, one GTP-Rab6A and one motor set per carrier. "
        "For the resolved pulse use 0.5/(U² T) recognition to match "
        "onward dispatch at unit partners. At 1 U polymer assume a 1 T "
        "trip with one ATP budget unit. Return motor and Rab6A to the "
        "usual post-trip pools. Pool ER docking and fusion at the "
        "l11_copi 0.8/T delay, with other regulators permissive."
    )
    source_cargo: Stock = reads_amount(U)
    marker: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recognition = parameter(0 / (U * U * T), nonnegative=True)
    travel = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    fusion = parameter(0.8 / T, nonnegative=True)
    load = cycle(rate=recognition * source_cargo * marker * motor,
                 per_cycle=[move(1, source_cargo, carrier), spend(1, marker), spend(1, motor)])
    transport = cycle(rate=travel * carrier * atp * track / (half + track),
                      per_cycle=[move(1, carrier, arrived), form(1, released), form(1, motor),
                                 move(1, atp, adp), form(1, pi)], publish_extent=True)
    merge = cycle(rate=fusion * arrived, per_cycle=[move(1, arrived, destination)], publish_extent=True)


carrier = cell.stock(cytosol, "rab6a_bicd2_er_carrier", U)
arrived = cell.stock(cytosol, "copi_independent_er_arrival", U)
route = RetrogradeCarrier(source_cargo=golgi, marker=mobile, motor=active, carrier=carrier,
                          track=polymer, arrived=arrived, released=delivered, destination=er,
                          atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# Include both new stocks in cargo totals. Only carrier retains Rab6A and motor.
start: dict[Stock, Quantity] = {carrier: 0 * U, arrived: 0 * U}

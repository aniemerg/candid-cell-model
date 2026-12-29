"""Q96G01, PMID 12447383. Rab6-dependent BICD1 recruitment to
Golgi membranes supports a COPI-independent retrieval route. Resolve
adaptor capture before motor recruitment. Supply a retrieval-eligible
Golgi cargo pulse, excluding unrelated clients. Shared arrival already
feeds ER fusion in l12_rab6_er. No additional fusion capacity.

At equal Rab6A input vary BICD1 and compare BICD2 loading and ER
returns. Waiting and moving each hold one cargo, one GTP-Rab6A and
one adaptor dimer. Moving also holds one dynein and one dynactin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import golgi
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l11_ric1 import mobile, delivered
from runs.contributions.l12_rab6_er import arrived
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BicdRetrieval(Component):
    source = __doc__
    cargo: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Borrow BICD2 retrieval recognition and movement, and dynactin
    # assembly and release scales. One ATP budget per successful trip.
    limit = parameter(2 / T, nonnegative=True)
    access = share(waiting, capacity=limit * waiting, grant=proportional)
    binding = parameter(0.5 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    travel = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * cargo * rab * adaptor,
                    per_cycle=[move(1, cargo, waiting), spend(1, rab), spend(1, adaptor)])
    cancel = cycle(rate=off * waiting, per_cycle=[move(1, waiting, cargo), form(1, rab), form(1, adaptor)])
    recruit = cycle(rate=binding * waiting * motor * scaffold,
                    per_cycle=[move(1, waiting, moving), spend(1, motor), spend(1, scaffold)])
    deliver = cycle(rate=travel * moving * atp * track / (1 * U + track), publish_extent=True,
                    per_cycle=[move(1, moving, arrived), form(1, released), form(1, adaptor), form(1, motor),
                               form(1, scaffold), move(1, atp, adp), form(1, pi)])


adaptor, waiting, moving = (
    cell.stock(cytosol, name, U) for name in (
        "available_bicd1_dimers", "rab6a_bicd1_waiting", "rab6a_bicd1_er_carrier",
    )
)
parts: tuple[Component, ...] = (
    BicdRetrieval(cargo=golgi, rab=mobile, adaptor=adaptor, waiting=waiting, motor=dynein,
                  scaffold=dynactin, moving=moving, track=polymer, released=delivered,
                  arrived=arrived, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, waiting, moving)}

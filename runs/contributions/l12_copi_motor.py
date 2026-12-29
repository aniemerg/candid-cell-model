"""Optional motor-assisted leg of COPI return on cytoplasmic microtubules.

Reactome R-HSA-6811426, PMID 17113389 (kinesin-2 in COPI recycling).
Use the KIF3AB cohort of l08_kif3 with KAP3 implicit. A retrieval-
competent coated cargo includes buffered RAB1:GTP and p24 dimers.
Resolve one SEC22B when assigning a carrier to this branch, without
inferring direct kinesin binding to SEC22B. Other carriers retain the
existing uncoating route. Vary polymer with a recognition-enabled Golgi
pulse and follow endosome positioning and BET1 complex availability.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l08_kif3 as kinesin, l11_copi as coat
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bet1 import sec22b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotorRetrieval(Component):
    source = (
        "Assume rapid track association proportional to polymer at low "
        "occupancy and half-maximal at 1 U dimer equivalents. Track is "
        "retained. At saturating tracks and unit free partners choose "
        "the 1.6/T basal uncoating hazard for capture. One effective "
        "ATP equivalent per carrier as in l08_kif3. Completion frees "
        "coat, motor and SNARE into their original pools and hands off "
        "to the existing inbound ER docking and fusion delay."
    )
    coated: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    inbound: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(3.2 / T, nonnegative=True)
    cargo_access = share(coated, capacity=ceiling * coated, grant=proportional)
    motor_access = share(motor, capacity=ceiling * motor, grant=proportional)
    snare_access = share(snare, capacity=ceiling * snare, grant=proportional)
    capture = parameter(1.6 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * coated * motor * snare * track / (track + 1 * U),
                 per_cycle=[spend(1, coated), spend(1, motor), spend(1, snare), form(1, moving)])
    travel = cycle(
        rate=turnover * moving * atp,
        per_cycle=[spend(1, moving), spend(1, atp), form(1, adp), form(1, pi),
                   form(1, inbound), form(1, recycled), form(1, motor), form(1, snare)],
        publish_extent=True,
    )


# Moving counts one cargo, coat, SEC22B and protected KIF3 motor apiece.
moving = cell.stock(cytosol, "kif3_sec22b_copi_loaded", U)
route = MotorRetrieval(coated=coat.loaded, motor=kinesin.motor, snare=sec22b, track=polymer,
                       moving=moving, inbound=coat.inbound, recycled=coat.free,
                       atp=kinesin.atp_c, adp=kinesin.adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {moving: 0 * U}

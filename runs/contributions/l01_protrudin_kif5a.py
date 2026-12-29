"""Q5T4F4 protrudin (ZFYVE27) and Q12840 KIF5A. Vary perinuclear
protrudin at fixed KIF5A and compare protrudin-bearing membrane moved
to the periphery, ATP used, and the KIF5A dimers left for GABARAP and
GABA-A receptor delivery in l01_kif5a, which uses the same motors.

PMID 21976701 (Matsuzaki 2011, Mol Biol Cell 22:4602; mouse brain,
HeLa cells, proteomics): endogenous protrudin and KIF5 associate.
Each promotes membrane protrusions, together more than additively,
and loss of either reduces them. Protrudin helps KIF5 associate with
Rab11, VAP-A and VAP-B, Surf4 and RTN3, so it is read as an adaptor
between the motor and those cargoes. Demonstrated: the complex, the
adaptor role and its direction on protrusion. Assumed: one KIF5A
dimer per protrudin-bearing membrane unit, every rate below, and one
effective plus-end step per trip.

The cargoes are not resolved one by one. A protrudin-bearing unit
stands for protrudin with whichever of them it carries, so this file
moves no Rab11, VAP, Surf4 or RTN3 stock and makes no claim about
their amounts. Protrusion extension itself is not modeled. Peripheral
units come back slowly, which lets a pulse reach a steady split
without a second motor. Optional neuronal cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif5a import motor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorTransit(Component):
    source = (
        "PMID 21976701 gives the complex and direction, no rate. "
        "Borrow l01_kif5a: 1/(U T) motor capture at unit inputs and "
        "1/(U T) stepping with one ATP per trip, so that protrudin "
        "and GABARAP cargo compete for KIF5A on equal terms. "
        "Assumed 2 T residence before the step and a 0.25/T return "
        "of peripheral units, a 4 T stay. The return absorbs "
        "retrograde transport and membrane recycling, which are "
        "not resolved. Cargo stays attached during ATP shortage."
    )
    motor: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    stepping = parameter(1 / (U * T), nonnegative=True)
    retrieval = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=loading * motor * waiting,
                    per_cycle=[move(1, waiting, carrier), spend(1, motor)])
    part = cycle(rate=off * carrier,
                 per_cycle=[move(1, carrier, waiting), form(1, motor)])
    deliver = cycle(rate=stepping * carrier * atp,
                    per_cycle=[move(1, carrier, distal), form(1, motor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    back = flow(source=distal, target=waiting, rate=retrieval * distal)


# Owned here: perinuclear protrudin units, units on a motor and
# peripheral units. KIF5A dimers keep their owner and their one policy
# (kif5a_motoraccess in l01_kif5a). Only the motor-bound state has two
# routes out, so it alone carries a policy.
waiting, carrier, distal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "perinuclear_protrudin_units", "protrudin_kif5a", "peripheral_protrudin_units",
))
parts: tuple[Component, ...] = (
    AdaptorTransit(motor=motor, waiting=waiting, carrier=carrier, distal=distal,
                   atp=atp_c, adp=adp_c, pi=phosphate_c).named("l01_protrudin_kif5a_transit"),
    Access(pool=carrier).named("l01_protrudin_kif5a_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

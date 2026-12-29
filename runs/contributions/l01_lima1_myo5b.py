"""Q9UHB6 LIMA1 (EPLIN) and Q9ULV0 myosin Vb. Vary mobile LIMA1 at
fixed MYO5B and compare apical NPC1L1, the cholesterol it takes up
(l01_npc1l1), the MYO5B left for the other motor routes (l11_myo5b,
l11_myo5b_aqp2, l01_rab8a_myo5b) and the LIMA1 left for actin side
binding and RAB40B tagging (l01_lima1, l09_rab40b).

PMID 29880681 (Zhang 2018, Science 360:1087; a Kazakh family with a
rare LIMA1 frameshift and low LDL cholesterol, plus Lima1-deficient
mice): LIMA1 is expressed in the small intestine on the brush border
membrane, it bridges NPC1L1 to a transportation complex containing
myosin Vb, and it facilitates cholesterol uptake. Mice without it
absorb less cholesterol.

Demonstrated: the bridge and its direction on uptake. Assumed: one
LIMA1 and one MYO5B per transport complex, one NPC1L1 carried per
trip, every rate below, and one ATP per trip. The brush border
membrane is written as the existing apical NPC1L1 pool, with no new
compartment.

What this adds: a second way for recycling NPC1L1 to reach the apical
surface, beside the cholesterol-sensitive route that l01_npc1l1 owns.
That route keeps its feedback and its rate; this one is not fed back
on, since none was reported, which is an unknown and not a zero. The
complex is retained and returned on delivery, so one complex can carry
many carriers. Because LIMA1 and MYO5B both have other work in this
cell, raising either moves NPC1L1 at the cost of the routes named
above. Optional intestinal cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_npc1l1 import resting, surface
from runs.contributions.l09_rab40b import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_myo5b import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BrushBorderDelivery(Component):
    source = (
        "PMID 29880681 gives the bridge and the direction, no rate. "
        "Assumed: 1/(U T) assembly of one LIMA1 with one MYO5B and "
        "0.5/T separation, the l01_lima1 contact scale; and 1/(U U T) "
        "delivery, so at 1 U complex and 1 U ATP a recycling carrier "
        "reaches the surface in the 1 T the cholesterol-sensitive "
        "route of l01_npc1l1 takes, making the two comparable at unit "
        "inputs. One effective ATP per trip, as for the other myosin "
        "V routes, with the step count and actin track pooled into it."
    )
    eplin: Stock = reads_amount(U)
    myosin: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    apical: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=assembly * eplin * myosin,
                     per_cycle=[move(1, eplin, complex_pool), spend(1, myosin)])
    separate = cycle(rate=separation * complex_pool,
                     per_cycle=[move(1, complex_pool, eplin), form(1, myosin)])
    carry = cycle(rate=delivery * complex_pool * waiting * atp,
                  per_cycle=[move(1, waiting, apical), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


# Owned here: the LIMA1:MYO5B transport complex. Mobile LIMA1 keeps its
# owner and its policy (mobile_eplin_access in l01_lima1), under which
# this assembly competes with actin side binding and RAB40B tagging.
# MYO5B keeps its owner and its policy (spine_myo5b_access in
# l11_myo5b). Recycling and apical NPC1L1 keep their owner; the
# recycling pool gained a second consumer here, so its one policy was
# added there. The complex has two routes out and carries a policy.
carrier = cell.stock(cytosol, "lima1_myo5b_transport", U)
parts: tuple[Component, ...] = (
    BrushBorderDelivery(eplin=client, myosin=motor, complex_pool=carrier, waiting=resting,
                        apical=surface, atp=atp_c, adp=adp_c,
                        pi=phosphate_c).named("l01_lima1_myo5b_npc1l1_delivery"),
    Access(pool=carrier).named("l01_lima1_myo5b_transport_access"),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}

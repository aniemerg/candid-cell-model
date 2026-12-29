"""Surface GLUT1 also carries dehydroascorbate, and glucose competes with it.

CPX-3111 (Complex Portal, ECO:0000353): four SLC2A1 (P11166) form
glucose transporter complex 1, a facilitative carrier that may also
transport dehydroascorbic acid. PMID 9228080 (Xenopus oocytes
expressing GLUT1, with CHO cell overexpression): apparent Km of
dehydroascorbate (DHA) transport by GLUT1 1.1 +/- 0.2 mM, inhibited
by D-glucose and other transported hexoses, and DHA is reduced to
ascorbate inside. Ascorbate itself is not carried. PMID 1429721
(human erythrocyte GLUT1): the native carrier is a homotetramer
whose structure does not depend on membrane density and is taken to
form before delivery to the surface.

So the tetramer needs no surface assembly step here. The surface
GLUT1 of l08_glut1 already counts transporter equivalents, one sugar
site each, and its glucose route across the plasma membrane is
present. The coupled antiparallel sites of the tetramer are not
resolved. What this file adds is the second substrate: DHA crosses
the plasma membrane on the same carrier, between the external DHA of
l08_glut14 and the cytosolic DHA of l02_clic1.

Routes that see it. Inside, CLIC1, GSTO2 and GLRX reduce DHA to
ascorbate at the cost of two GSH each, GLUT10 moves it into the ER,
and GLUT14 shares the external pool. Glucose on either side occupies
the carrier, so higher glucose lowers DHA entry. The reverse effect
on glucose is neglected: DHA is far below its Km wherever glucose is
near its own, so l08_glut1 keeps its glucose-only occupancy. Use a
joint law there if DHA is ever pulsed to the U scale.

Silent while external DHA or surface GLUT1 is empty, as both start.
Compare cytosolic ascorbate gain and GSH use at equal external DHA
across external glucose. Hepatocyte SLC2A1, 2.08e4 total copies per
cell (PMID 35579278 EV2 Tab3 row 3419), is not mapped to U since the
surface and active fractions are unresolved. Implemented without
execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_clic1 import dha
from runs.contributions.l08_glut1 import carrier, downhill
from runs.contributions.l08_glut14 import external
from runs.contributions.l08_trarg1 import glucose, outside


class Glut1Dehydroascorbate(Component):
    source = (
        "PMID 9228080, measured apparent Km 1.1 mM for DHA on GLUT1 "
        "in oocytes. Borrowed from l08_glut1: glucose Km 6.6 mM "
        "(PMID 3993905) as 1.32 U at 5 mM per U, symmetric "
        "facilitated diffusion, equal volumes, net downhill "
        "transfer only and 1/T maximal turnover per transporter "
        "equivalent. The preference 6.6/1.1 = 6 is the ratio of "
        "the two Km values and places DHA on the glucose scale, "
        "an assumption because the DHA pools are illustrative. "
        "Equal maximal turnover for both substrates is assumed. "
        "Mutually exclusive occupancy by glucose and DHA."
    )
    carrier: Stock = reads_amount(U)
    sugar_out: Stock = reads_amount(U)
    sugar_in: Stock = reads_amount(U)
    oxidized_out: Stock = reads_amount(U)
    oxidized_in: Stock = reads_amount(U)
    half = parameter(1.32 * U, within=(0.001, 1000))
    preference = parameter(6.0, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * carrier * preference / (
        half + sugar_out + sugar_in + preference * (oxidized_out + oxidized_in))
    enter = flow(source=oxidized_out, target=oxidized_in,
                 rate=_scale * downhill.of(oxidized_out, oxidized_in), publish_total=True)
    leave = flow(source=oxidized_in, target=oxidized_out,
                 rate=_scale * downhill.of(oxidized_in, oxidized_out), publish_total=True)


parts: tuple[Component, ...] = (
    Glut1Dehydroascorbate(carrier=carrier, sugar_out=outside, sugar_in=glucose,
                          oxidized_out=external, oxidized_in=dha).named("l09b_glut1_dehydroascorbate"),
)
# No new stock. Glucose and the carrier are only read. Cytosolic DHA keeps the
# policy in l12_gsto2. External DHA gains a second draw here, so its one
# policy is published with its declaration in l08_glut14.
start: dict[Stock, Quantity] = {}

"""R-HSA-198818. GLUT3 carries dehydroascorbate as well as GLUT1.

The record gives two catalysts for dehydroascorbate entry, SLC2A1 and
SLC2A3, and the cell has only the first. l09_glut1_dha adds the DHA leg
to the surface GLUT1 of l08_glut1, between the extracellular pool of
l08_glut14 and the cytosolic pool of l02_clic1, with glucose competing
for the same site. l08_glut3 builds surface GLUT3 but carries only
galactose on it, so the second catalyst of the record had no DHA leg.
This file adds it on that carrier.

Evidence by kind. Measured: PMID 9228080 for DHA transport by GLUT1 and
its inhibition by glucose, already used in l09_glut1_dha, and
PMID 10862609, the record's second reference, for the isoforms GLUT1 and
GLUT3 both transporting dehydroascorbic acid, which is what puts SLC2A3
in the catalyst group at all. Borrowed: every constant. The
Glut1Dehydroascorbate component of l09_glut1_dha is instantiated
unchanged on the GLUT3 carrier, so this leg keeps its 1.32 U glucose
half-point on the 5 mM per U scale, its preference of six for DHA as the
ratio of the two GLUT1 affinities, its symmetric downhill-only transfer
and its 1/T maximal turnover per transporter equivalent. Assumed, and
the clear weakness: those are GLUT1 numbers. GLUT3 is the higher-affinity
glucose transporter of the two, so using GLUT1's glucose half-point here
understates how strongly glucose occupies GLUT3 and therefore overstates
DHA entry on it when glucose is present. No GLUT3-specific affinity for
either substrate is converted, which is an unknown rather than a claim
that the two isoforms behave alike, and it is the first thing to replace.
Also assumed, as in l09_glut1_dha: mutually exclusive occupancy by
glucose and DHA, equal maximal turnover for both substrates, equal
effective volumes, and no reverse effect of DHA on the glucose route,
which l08_glut3 keeps for its own sugars.

What changes and who sees it. The extracellular DHA pool falls while the
cytosolic one rises, and the reverse when the inside is fuller, since the
transfer is downhill only in each direction. Both pools are the ones
GLUT1 already uses, so the two carriers now compete for one external DHA
supply and add into one cytosolic pool, and raising glucose on either
side slows both legs. The shared glucose pools are those of l08_trarg1,
which GLUT1, GLUT4 and the other carriers draw.

What uses the delivered cargo. Inside, CLIC1 in l02_clic1, together with
GSTO2 and the glutaredoxin route, reduces dehydroascorbate back to
ascorbate at the cost of two glutathione each, and GLUT10 moves it into
the ER; the ascorbate they make is what the dioxygenases and the
collagen hydroxylases draw. That cytosolic pool had several draws and no
allocation policy, so one is added at its declaration. The carrier is
read and retained, and l08_glut3 owns its surface supply and its loss,
so changing GLUT3 there moves galactose and this cargo together.

Silent by default, as the GLUT1 leg is: surface GLUT3 and both DHA pools
start empty. Compare cytosolic ascorbate gain, glutathione use and the
GLUT1 leg at equal external DHA as surface GLUT3 and external glucose
vary. Count DHA on both sides and the ascorbate made from it.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_clic1 import dha
from runs.contributions.l08_glut14 import external
from runs.contributions.l08_glut3 import carrier
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l09_glut1_dha import Glut1Dehydroascorbate


class Glut3Dehydroascorbate(Glut1Dehydroascorbate):
    source = (
        "R-HSA-198818 with PMID 10862609 for GLUT3 carrying "
        "dehydroascorbate. Every constant is the GLUT1 one from "
        "l09_glut1_dha, including its 1.32 U glucose half-point and its "
        "preference of six; no GLUT3 affinity for either substrate is "
        "converted here, so glucose occupancy of this carrier is "
        "understated, GLUT3 having the higher glucose affinity of the "
        "two. Same exclusive occupancy, equal turnover and downhill-only "
        "transfer. The carrier is read and retained."
    )


# No new stock: the carrier, both DHA pools and both glucose pools are
# declared elsewhere, so this file declares nothing and starts nothing.
parts: tuple[Component, ...] = (
    Glut3Dehydroascorbate(carrier=carrier, sugar_out=outside, sugar_in=glucose,
                          oxidized_out=external, oxidized_in=dha).named("l08b_glut3_dehydroascorbate"),
)
start: dict[Stock, Quantity] = {}

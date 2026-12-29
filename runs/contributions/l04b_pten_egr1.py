"""Put EGR1 on the PTEN promoter, so a stress-induced factor feeds the PTEN
transcript that this cell's microRNA competition and translation already use.

Reactome R-HSA-8944078 "EGR1 binds the PTEN gene promoter" (human release
99, in R-HSA-8943724 Regulation of PTEN gene transcription).

Measured context. PMID 11781575 (Virolle et al., Nat Cell Biol 2001)
reports that the EGR1 transcription factor directly activates PTEN during
irradiation-induced signalling: the contact is direct and the context is
stress, which is why this arm is driven by the mobile EGR1 pool rather
than by a constitutive weight. The paper gives no occupancy, affinity or
rate, so the contact scales are borrowed from the other single-factor
promoter contacts in this cell.

What the output feeds, which is why this is worth adding. The PTEN
transcript already exists here as the shared target of a whole ceRNA
network: l06_vapa declares pten_mrna with its allocation policy and runs
the PTENP1 pseudogene, the miR-17, miR-20, miR-21, miR-26 and miR-106
guide cohorts and their AGO2 and TNRC6C complexes against it, and
l06_mir137 and l12_mldhr translate what survives into PTEN protein. Until
now that transcript cohort had no transcriptional source, so the network
ran on a supplied pool. With this element, EGR1 availability sets how
much message enters the competition: more message titrates the shared
loaded RISC complexes away from the pseudogene and the other targets and
raises the PTEN protein the phosphoinositide arms of this cell depend on.

What is shared, and what it costs elsewhere. Mobile EGR1 is the limiting
partner, declared and allocated in l09_midn, where MIDN pairs with it and
the EP300 reporter site takes it, and NAB1 masks that site in l04_nab1;
an element occupied here is EGR1 unavailable to those, so the reporter
output falls as PTEN message rises. The Pol II completion share and the
free ribosome pool downstream are the usual shared quantities.

Assumed and omitted. One EGR1 per effective element: the promoter
sequence carries more than one GC-rich EGR1 site, and pooling them into
one footprint is the same simplification the other promoters here make.
NAB1 and NAB2 repress EGR1 target promoters generally, and the geometry
for that exists in l04_nab1 and l07_egr2_nab2, but Virolle et al. do not
test it at PTEN, so no mask is added and that input is unknown here, not
zero. The irradiation input itself is not represented: it reaches this
element only through whatever already makes mobile EGR1, which starts
empty, so in an unstressed cell this element stays vacant. No new
translation or loss is added; the message keeps its owner's handling.

Supply the element and compare pten_mrna, the guide-bound cohorts, PTEN
protein and the EP300 reporter across an EGR1 pulse. Illustrative, not a
prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_vapa as targets, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_midn import mobile
from runs.nuclear_inventory import cell, nucleus


class PtenElement(PromoterBinding):
    source = (
        "PMID 11781575 for direct EGR1 activation of PTEN under "
        "irradiation. One EGR1 per effective element, pooling the GC-rich "
        "sites, with the open-dependent 1/(U T) capture and 2 T residence "
        "borrowed from the other single-factor contacts here."
    )


class PtenOutput(MNTTemplate):
    source = (
        "PMID 11781575, direction only. One PTEN RNA per allocated "
        "completion, into the one pten_mrna cohort of l06_vapa."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "pten_promoter_egr1_element", "pten_promoter_egr1",
))
# Mobile EGR1 keeps its one policy in l09_midn and the PTEN message its
# own in l06_vapa; this arm only adds to that message, never draws it.
# Both element states here are drawn by one component.
parts: tuple[Component, ...] = (
    PtenElement(free=mobile, vacant=vacant, bound=bound, opened=ac.opened,
                closed=ac.closed).named("l04b_pten_egr1_binding"),
    PtenOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=targets.pten_message).named("l04b_pten_egr1_output"),
)
# One element cohort at the scale the other conditional promoters here use.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U}

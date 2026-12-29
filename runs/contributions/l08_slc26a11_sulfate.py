"""SLC26A11 also brings sulfate in with a proton, the mode its own
module left out (R-HSA-9941470, Reactome human release 99, "SLC26A11
imports SO4(2-) and H+ into cytosol").

What the cell had. l09_slc26a11 builds two conditional surface cohorts
for this protein and says in as many words that it keeps the two
assignments separable: a 1:1 chloride/bicarbonate exchange on one and a
basal chloride conductance on the other, with "No pH inference" and no
sulfate anywhere. The reaction here is the third assignment, and the one
the protein is named for.

The reaction and its evidence. Reactome's summation: the
"Sodium-independent sulfate anion transporter SLC26A11 transports a
sulfate anion (SO4(2-)) together with a proton from extracellular space
to the cytosol (Vincourt et al. 2003)" -- PMID 12626430, this event's
single reference, read here through Reactome's record of it because
Europe PMC was unavailable at the time of writing, so no kinetic
constant is taken from the paper and none is invented. What is used is
the part Reactome states and that distinguishes this route from every
other sulfate entry in the cell: it is sodium-independent, 1 H+ per
SO4(2-). SLC13A1 in l08_slc13a1 carries one sulfate with three sodium
ions, and SLC26A2 in l02_slc26a2 exchanges sulfate for oxalate, so this
third route costs neither the sodium gradient nor a counter-anion, only
the proton it brings with it.

Which source and destination move oppositely, and what uses the cargo.
The external sulfate pool of l08_sulf1 falls and the cytosolic
inorganic sulfate pool of l08_slc13a1 rises, one for one. What uses it:
PAPSS1 in that same module activates cytosolic sulfate to APS at one
ATP, which is the entry to PAPS and from there to every sulfotransferase
the cell carries -- SULT2A1 and SULT2B1, the bile acid and cholate
sulfations, the indoxyl route. So a sulfate pulse that enters here
reaches sulfation without spending sodium, which is the comparison this
route makes possible against SLC13A1 at the same external pool. The
carrier is read and retained; nothing recycles.

Assumed, and what the fixed values absorb. No affinity is carried, so
the external midpoint is 1 U on the 10 mM/U scale l08_slc13a1 and
l02_slc26a2 both use for sulfate, and the maximal turnover is 1/T per
surface U, borrowed from the two l09_slc26a11 modes. One coefficient
therefore absorbs the true turnover, the surface fraction and the
driving force. The proton is buffered, as it is in every other
acid-base step in this cell, so the cotransported H+ is accounted for
in the stoichiometry stated here and not debited from a pool: there is
no cytosolic proton stock to debit, and declaring one for this step
alone would assert a pH balance the cell does not keep. That is the one
part of the reaction this module does not carry, and it is why the
route is written as uptake rather than as a pH-dependent transport.

A stated limitation. All three modes read the same surface cohorts and
no capacity is divided between them, so the three add rather than
compete. That holds only while total occupancy is low, the same caveat
l08b_smct1_cargoes states for its carrier. Partitioning them would mean
changing the two components in l09_slc26a11, whose owner keeps them.
This module uses the exchange cohort rather than the channel one,
because a coupled cotransport belongs with the carrier mode and not
with a conductance; both start at zero there, so the route is silent
until that cohort is supplied.

This module declares no stock and sets no starting amount: the two
sulfate pools and the carrier cohort all belong to their owners, and
l08_sulf1 publishes the allocation for the external pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_slc13a1 import inside, outside
from runs.contributions.l09_slc26a11 import exchanger


class SulfateProtonEntry(Component):
    """Sodium-independent sulfate uptake on the SLC26A11 carrier.

    One sulfate crosses per proton; the proton is buffered. Saturable
    in the external pool, so the route cannot outrun its supply, and
    the denominator never empties.
    """

    source = (
        "R-HSA-9941470 with PMID 12626430 as Reactome records it: "
        "sodium-independent transport of one sulfate together with one "
        "proton into the cytosol. No constant is carried. Assume a 1 U "
        "external midpoint on the 10 mM/U sulfate scale of l08_slc13a1 "
        "and l02_slc26a2, and 1/T maximal turnover per surface U as in "
        "the two l09_slc26a11 modes. Protons buffered; no sodium and no "
        "counter-anion, which is the measured distinction from the "
        "other two sulfate routes in this cell."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = flow(source=outside, target=inside,
                  rate=turnover * carrier * outside / (half + outside), publish_total=True)


parts: tuple[Component, ...] = (
    SulfateProtonEntry(carrier=exchanger, outside=outside,
                       inside=inside).named("l08_slc26a11_sulfate_entry"),
)
# Illustrative: supply the SLC26A11 exchange cohort against the external
# sulfate pulse and compare APS and PAPS output, and cytosolic sodium,
# with this route against SLC13A1 alone at the same external sulfate.
# Count each sulfate once across external, cytosolic, APS and the
# sulfated products.
start: dict[Stock, Quantity] = {}

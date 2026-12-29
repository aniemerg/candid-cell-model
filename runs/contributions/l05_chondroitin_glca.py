"""R-HSA-1971491. The other half of the alternation, which closes the
chondroitin chain cycle this cell could not run.

l05_chondroitin_galnac added the GalNAc transfer and said plainly that
its glucuronate-terminated acceptor had no producer, because the
alternating transfer was not in the cell. This is that transfer: the
same polymerase takes a GalNAc-terminated site and adds glucuronate,
giving back the chain end the GalNAc step needs. With both halves the
chain elongates in a cycle, each turn spending one UDP-GalNAc and one
UDP-glucuronate and returning two UDP. The event's references are PMID
18316376, 23774590, 12907687 and 21129727.

What limits the step, and what it costs elsewhere: the
GalNAc-terminated site is now wanted by three reactions, 6-O
sulfation by CHST7 (l01_chst7), 4-O sulfation by CHST3 (l05b_chst3)
and this elongation, so the ceiling on its one allocation is raised
there from two unit demands to three. That competition is the real
content: a chain that is sulfated at the terminal GalNAc is a chain
that stops growing in this account, and a chain that keeps growing is
one the sulfotransferases do not modify. Which way it goes is set by
the sulfotransferase and polymerase amounts and by the two donor
pools, PAPS on one side and the nucleotide sugars on the other.

Compartment, stated plainly: this cell has no Golgi-luminal
UDP-glucuronate pool with an owner. The cytosolic pool of l01_has1,
which hyaluronan synthesis draws on, is used here as a stand-in, so
chondroitin elongation and hyaluronan synthesis compete for one
glucuronate pool and the transport step into the lumen is absorbed.
That is the same stand-in other modules make for luminal ions and
donors, and a transported luminal pool with its own owner would
replace it. The UDP returned goes to the Golgi pool, as in the GalNAc
half.

Absorbed or unresolved: one complex stock for the polymerase, no
subunit resolved, and sites counted rather than residues on a chain of
any length, as l01_chst7 counts them. Chain initiation on the linkage
tetrasaccharide is still absent, so the cycle elongates whatever ends
exist rather than starting new chains, and the proteoglycan cores the
event lists are not resolved as carriers. The rate is the same
borrowed 1/(U² T) Golgi transfer scale as the GalNAc half, with
manganese and luminal pH buffered; no constant comes from the
references. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_chst7 import sites
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import udp
from runs.contributions.l05_chondroitin_galnac import ChainElongation, acceptor, enzyme


class GlucuronateTransfer(ChainElongation):
    source = (
        "Reactome R-HSA-1971491 with the same CHSY1:CHPF type "
        "polymerase. Inherits the GalNAc half's law and its borrowed "
        "1/(U² T) Golgi transfer scale: one UDP-glucuronate spent, one "
        "UDP returned, the enzyme retained, manganese and luminal pH "
        "buffered. The donor is the cytosolic pool, a stand-in for a "
        "luminal one that has no owner."
    )


parts: tuple[Component, ...] = (
    GlucuronateTransfer(enzyme=enzyme, donor=uronate, spent=udp, acceptor=sites,
                        product=acceptor).named("l05_chondroitin_glca_transfer"),
    # No new stock. The GalNAc-terminated sites keep the one allocation
    # of l01_chst7, whose ceiling this change raises; UDP-glucuronate
    # keeps the policy of l01_has1; the chain end and the polymerase
    # keep theirs in l05_chondroitin_galnac.
)
start: dict[Stock, Quantity] = {}

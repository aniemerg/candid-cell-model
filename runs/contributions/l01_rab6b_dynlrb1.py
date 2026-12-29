"""Q9NP97 DYNLRB1 (roadblock-1) and Q9NRW1 RAB6B. Vary the free dynein-1
roadblock dimer pool and compare the Rab6B carriers left for MYO5A and
ELKS1 capture at the presynapse (l12_rab6b), and the roadblock dimers
left to complete dynein-1 intermediate chain sets (l01_dync1i1).

PMID 18044744 (Wanschers 2008, Cell Motil Cytoskeleton; yeast
two-hybrid, pulldowns and neuronal cells): Rab6 family proteins,
Rab6B included, interact with the dynein light chain DYNLRB1, which is
read as linking Rab6 carriers to the dynein motor. The two other
records are the DYNLRB intermediate-chain binding study (PMID
12077152, in the cell as the pooled roadblock dimer of l01_dync1i1)
and a Rab6 effector survey (PMID 16083906).

Demonstrated: the Rab6B to DYNLRB1 interaction. Assumed: 1:1 binding,
both rates, and that a free roadblock dimer is what the carrier takes.
The dimer is the cell's pooled DYNLRB1 and DYNLRB2 stock, so this
route reads it as its DYNLRB1 share.

What this writes is availability on both sides. A carrier holding a
roadblock dimer is not free for MYO5A or ELKS1, and a dimer on a
carrier is not available to finish a dynein-1 intermediate chain set,
so the two routes draw on each other. Not modeled: retrograde movement
of the marked carrier, because the dynein-1 motor's cargo routes in
this cell are built elsewhere and no rate links them to Rab6B here.
That is an unknown and not a zero. The hepatocyte total of 2.08e5
DYNLRB1 copies per cell in the entry covers every form, bound included,
and is not converted to U. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_dync1i1 import roadblock
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_rab6b import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CarrierLightChain(SkaPairing):
    source = (
        "PMID 18044744 gives the interaction, no affinity. Assumed "
        "1/(U T) encounter and 2 T residence, the l01_ska2 scale, "
        "which is also the MYO5A capture scale the carrier faces in "
        "l12_rab6b, so the two draws on a carrier start even."
    )


# Owned here: the carrier holding a roadblock dimer. The Rab6B carrier
# keeps its owner, l12_rab6b, and its one policy there (the access
# share of TerminalCapture). The roadblock dimer keeps its owner,
# l01_dync1i1; it gained a second consumer here, so its one policy was
# added there. The held state has one route out, release.
held = cell.stock(cytosol, "rab6b_carrier_dynlrb1", U)
parts: tuple[Component, ...] = (
    CarrierLightChain(first=mobile, second=roadblock, pair=held).named("l01_rab6b_takes_dynlrb1"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

"""UPB-Q16555-Q8N3F8. CRMP2 (DPYSL2) on MICAL-L1 keeps internalized
transferrin receptor out of the recycling compartment.

PMID 20801876 (HeLa): Crmp2 is a MICAL-L1 partner in non-neuronal
cells. Depleting Crmp2, like depleting MICAL-L1 or EHD1, moves
internalized transferrin from peripheral vesicles to the endocytic
recycling compartment, and that move needs microtubules and dynein.
So the pair restrains dynein-based carriage to the ERC. The record
PMIDs 14685275, 16260607 and 17250651 concern the wider MICAL and
CRMP families and add no rate.

Coded here: one unmodified CRMP2 set of l01_crmp2 pairs reversibly
with one available MICAL-L1 of l01_micall1. l01_rab15 reads the
pair and lowers its diversion of sorting-endosome TFRC to the ERC,
so more receptor takes the rapid return. A paired CRMP2 is absent
from tubulin, NUMB and Sema3A routes, and a paired MICAL-L1 from
gamma-tubulin docking, EHD1 recruitment at the mother centriole and
Rab8 routes. Dynein and its adaptor on these carriers are not
resolved; the restraint acts on whatever diversion l01_rab15 is
given, which is zero by default. EHD1 on the pair is not counted.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_crmp2 import free
from runs.contributions.l01_micall1 import adapter
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalCrmp(SkaPairing):
    source = (
        "PMID 20801876 co-precipitation and two-hybrid. Assume one "
        "CRMP2 set per MICAL-L1, 1/(U T) encounter and 2 T residence. "
        "No affinity measured. Phosphorylated CRMP2 is not paired."
    )


pair = cell.stock(cytosol, "endosomal_micall1_crmp2", U)
parts: tuple[Component, ...] = (
    EndosomalCrmp(first=free, second=adapter, pair=pair).named("l02_crmp2_micall1_pairing"),
)
# Pair counts one CRMP2 set and one MICAL-L1. One exit, so no policy.
start: dict[Stock, Quantity] = {pair: 0 * U}

"""Human-GEM MAR00493. Follow C16:0 into sn-1 of ER LPA.

GPAT4 now competes with CPT1 for palmitoyl-CoA. When AGPAT4 is
present, FADS1 can supply a C20:4 second chain. One glycerol-3-P and
two acyl-CoA yield one 16:0/20:4 PA and two CoA. Count the mixed
species by formation extent until incorporation in the ER PA pool
for lipin. Keep peroxisomal DHRS7B product separate.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l03_gpat3 import OleoylLPAAcylation
from runs.contributions.l10_ctdnep1 import pa
from runs.contributions.l11_agpat4 import active
from runs.contributions.l11_gpat4 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PalmitoylEntry(OleoylLPAAcylation):
    source = (
        "Q86UL3 RHEA:35724 and PMID 18238778 microsomal GPAT4. "
        "Select palmitoyl donor, borrowing l11_gpat4 1/(U² T) "
        "dilute coefficient. Keep its existing enzyme supply."
    )


class ArachidonoylCompletion(OleoylLPAAcylation):
    source = (
        "Q9NRZ5. Use palmitoyl acceptor of the mouse comparison cited "
        "in l11_agpat4 and borrow its 1/(U² T) for human AGPAT4 at "
        "low occupancy. Assume rapid PA mixing at the ER."
    )


lpa = cell.stock(cytosol, "er_1_palmitoyl_lpa", U)
first = PalmitoylEntry(active=enzyme, donor=acyl_c, acceptor=glycerol3p, product=lpa, released=coa)
second = ArachidonoylCompletion(active=active, donor=acyl, acceptor=lpa, product=pa, released=coa)
parts: tuple[Component, ...] = (first, second)
start: dict[Stock, Quantity] = {lpa: 0 * U}

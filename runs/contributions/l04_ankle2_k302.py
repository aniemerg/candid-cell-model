"""R-HSA-9667952, human cell evidence PMID 27875273 for
SIRT2-dependent K302 deacetylation in nuclear envelope reassembly.
Index the cytosolic face of the same chromosome-facing ER contacts
as l11_ankle2. Assume only the deacetylated cohort is available
to support PP2A. This coarse gate does not establish altered affinity.

At mitotic exit partition the initial scaffold between free and
K302ac. Compare lamin bridges at varying BEX4 and equal total
cytosolic SIRT2. Include anchored sites and free loss in the
scaffold balance. One cytosolic NAD gives one NAM and acetyl-ADPR.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_ankle2 as envelope, l12_bex4 as cyt
from runs.contributions.l07_sirt1 import H4K16Turnover
from runs.nuclear_inventory import cell, nucleus


class AnkleErasure(H4K16Turnover):
    source = "Borrow cytosolic SIRT2 tubulin activity 0.5/(U² T) and buffer water."


marked = cell.stock(nucleus, "er_ankle2_k302ac", U)
parts: tuple[Component, ...] = (
    AnkleErasure(enzyme=cyt.active, modified=marked, available=envelope.scaffold, cofactor=cyt.nad,
                 released=cyt.nicotinamide, acetyl_product=cyt.acetyl_adpr),
)
start: dict[Stock, Quantity] = {marked: 0 * U}

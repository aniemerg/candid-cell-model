"""A conditional TRIM72 sink competes for unmarked IRS1.

Q6ZMU5. PMID 32055715 reports IRS1 PH-domain binding by SPR, several
oligomeric states and weak intrinsic ligase activity. DOI 10.1038/nature11834
supports IRS1 disposal in mouse muscle. Enable this extrapolation only
with an explicit pulse of competent sarcolemmal TRIM72 sites. Assume
marked and PI3K-bound IRS1 inaccessible. Compare AKT1 priming with
equal IRS1 input and count bound, tagged, occupied and products as
one IRS1 each alongside receptor intermediates and l01_tns2 pools.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tns2 import bare
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions import l09_turnover as p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation

# Count binding sites facing cytosol, independent of oligomer size.
active = cell.stock(cytosol, "sarcolemmal_active_trim72_sites", U)
bound = cell.stock(cytosol, "trim72_irs1", U)
tagged = cell.stock(cytosol, "trim72_tagged_irs1", U)
occupied = cell.stock(cytosol, "proteasome_irs1", U)
products = cell.stock(cytosol, "irs1_peptide_equivalents", U)
# Borrow FEM1A encounter, escape and one-package commitment for the
# activated subset only. No basal human IRS1 turnover rate inferred.
capture = Recognition(free=active, client=bare, complexed=bound, donor=donor,
                      tagged=tagged).named("trim72_recognition")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_irs1")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_irs1")
parts: tuple[Component, ...] = (
    capture, delivery, processing,
    p.Access(pool=active).named("trim72_access"),
    p.Access(pool=bound).named("trim72_irs1_access"),
    synthesis(active, 0 * U / T, source="Muscle pulse only, no continuous replacement."),
    degradation(active, 0.1 / T, source="Borrow idle TNS2 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bound, tagged, occupied, products)}

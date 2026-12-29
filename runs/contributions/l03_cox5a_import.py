"""P20674 PMID 28844695, R-HSA-9839113. COX5A is a
nuclear-encoded matrix-facing accessory subunit of complex IV.
Use shared translation, TOM, TIM23-PAM and MPP delivery as
for TFAM. Assume rapid folding and membrane association on
leader release. Only mature orphan can enter l03_cox5a.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_cox5a import free
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


message = cell.stock(cytosol, "cox5a_mrna", U)
engaged = cell.stock(cytosol, "cox5a_ribosomes", U)
precursor = cell.stock(cytosol, "precursor_cox5a", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("cox5a", precursor, free)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_cox5a"),
    # TOM entry here and SIFI commitment in l03_sifi_cox5a both draw.
    Access(pool=precursor).named("precursor_cox5a_access"),
)
# Hold COX4 and heme supply fixed and vary COX5A message.
# Count a translated chain once through transit and orphan
# exposure, AFG3L2 disposal or reservation. Completed IV alone
# couples cytochrome c oxidation to oxygen uptake and drive.
start.update({message: 0 * U, engaged: 0 * U, precursor: 0 * U})

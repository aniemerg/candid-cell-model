"""Q6P4F2, PMIDs 28001042, 29259115 and PMC7456137. Select
the FDX2 cohort receiving its [2Fe-2S] from preloaded CISD3.
Imported apo FDX2 cannot donate electrons. After cluster receipt,
shared FDXR uses NADPH to reduce two holo carriers. Their late
assembly clients include ACO2 and NDUFS7. The separate early
ISC reaction still buffers reductant and is outside this comparison.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_cisd3 import apo2
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


message, inactive, engaged, precursor = (
    cell.stock(cytosol, "fdx2_" + name, U)
    for name in ("mrna", "inactive", "ribosomes", "precursor")
)
# Assume conventional TOM, TIM23-PAM and MPP delivery with generic
# TFAM timing. Count newly delivered chains over a short interval
# without extra retirement of the pre-existing closed FDX2 cohort.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("fdx2", precursor, apo2)
parts += (
    tr.MessageDecay(message=message, inactive=inactive).named("fdx2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_fdx2"),
)
# At fixed CISD3 and apo FDX1 vary FDX2 message. Count one
# processed chain per released leader across apo + oxidized +
# reduced states. New reduction competes for matrix NADPH.
start.update({s: 0 * U for s in (message, inactive, engaged, precursor)})

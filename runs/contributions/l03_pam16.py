"""Q9Y3D7, PMID 20053669 and PMC8605242. MAGMAS is PAM16.
One free matrix-face chain enters either the DNAJC15 or DNAJC19
assembly route. Track an imported cohort of the shared form.
No independent ATPase assigned to the J-like protein.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr, l03_p5cs as pam
from runs.contributions.l02_timm44 import pam16
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


message, inactive, engaged, precursor, outer = (
    cell.stock(cytosol, "pam16_" + name, U)
    for name in ("mrna", "inactive", "ribosomes", "precursor", "tom_bound")
)
ims, inner, bound = (
    cell.stock(matrix, name, U) for name in ("ims_pam16", "tim23_pam16", "hspa9_adp_pam16")
)
# Approximate delivery through pre-existing TOM/PAM and rapid
# maturation on release, without requiring a particular cleavage.
# Borrow ALDH18A1 transport cost with generic lumped exchange.
# Mean total half-life (h), human hepatocytes PMID 29449567
# Data 2 row 3243. Free proxy only, 10 min/T.
loss = 0.693147 / (((67.992 + 65.003) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("pam16_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_pam16"),
    TomTransit(pore=free, cargo=precursor, engaged=outer, delivered=ims).named("pam16_tom"),
    pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named("pam16_entry"),
    pam.MatrixMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=bound,
                    imported=pam16, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate).named("pam16_motor"),
    degradation(pam16, loss, source="Approximate loss of unpaired matrix-face MAGMAS."),
)
# With J partners available, vary message and compare initial
# HSPA9 occupancy to subsequent PAM slot formation. Each new
# channel reserves one MAGMAS. Include both J-bound intermediates.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, inactive, engaged, precursor, outer, ims, inner, bound)
}

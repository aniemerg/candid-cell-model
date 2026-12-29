"""P04114. Select one apoB-100 per native LDL, preserving
the l02_galnt11 particle unit. PMID 10574927 reports saturable
binding of native LDL to vascular-cell biglycan even without
added LPL. Restrict to a matrix cohort with accessible sulfated
chains, excluding LPL bridges and modified LDL uptake.

At matched native LDL vary matrix biglycan. Compare first-pass
LDLR delivery and collagen VI occupancy. Count one particle in
each retained complex alongside accessible, receptor-bound and
delivered particles. The same biglycan core cannot simultaneously
occupy collagen in this limiting case. Total hepatocyte APOB does
not measure extracellular particle concentration.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_bgn import ProteoglycanRetention, bgn
from runs.contributions.l02_galnt11 import ldl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApoBRetention(ProteoglycanRetention):
    source = (
        "Assume one LDL per available core. Borrow collagen VI "
        "1/(U T) encounter and 4 T residence for this reversible "
        "matrix contact. Neglect clustering and degradation."
    )


held = cell.stock(cytosol, "biglycan_native_ldl_apob100", U)
parts: tuple[Component, ...] = (ApoBRetention(core=bgn, partner=ldl, bound=held),)
start: dict[Stock, Quantity] = {held: 0 * U}

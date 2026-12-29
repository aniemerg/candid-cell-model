"""REV-ERBα can repress its own promoter after heme acquisition.

R-HSA-9934780. PMID 8622974 supports homodimer binding and repression
on the human promoter. Use the holo form and one NCOR1 as at ARNTL
(PMID 18037887). Borrow that concerted capture rate at unit inputs
and 2 T residence. Assume one effective initiation footprint so
repression excludes both ROR and CLOCK loading without displacing
already engaged activators. Do not consume heme or charge a second
NCOR1 to the same state.

At equal RORA sets, compare absent and 0.1 U heme-loaded receptors.
With NCOR1 available, autorepression limits new REV-ERBα production
and competes with ARNTL and ELOVL3 repression. Count blocked once
toward the common 0.001 U NR1D1 total, once for NCOR1 and twice
for both receptor and heme. Release returns both holo units.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_nr1d1 as rev
from runs.nuclear_inventory import cell, nucleus


blocked = cell.stock(nucleus, "nr1d1_promoter_two_holo_nr1d1_ncor1", U)
parts: tuple[Component, ...] = (
    rev.RevSilencing(holo=rev.loaded, corepressor=rev.ncor, promoter=rev.site,
                     blocked=blocked).named("nr1d1_autorepression"),
)
start: dict[Stock, Quantity] = {blocked: 0 * U}

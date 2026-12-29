"""UPB-Q15468-Q9HC77. STIL brings CPAP to the procentriole base.

PMID 22020124 (Tang et al. 2011, EMBO J; human cells): STIL binds
CPAP (CENPJ) directly and forms a complex with SAS-6. Depleting STIL
blocks duplication and CPAP-driven elongation and keeps SAS-6 and
CPAP from reaching the base of the nascent procentriole. A CPAP
variant that binds STIL weakly is linked to microcephaly. The
abstract names no binding domains and gives no affinity or rate.

A STIL unit already seeded with SAS-6 (l05_stil seeded) captures one
CPAP-bearing wall set (l01_cep135 wall) into a counted procentriole
state. So CPAP arrival at this site needs STIL, PLK4 priming and
SAS-6 first, the reported dependence. A held wall set is unavailable
to the CEP135 material-first route, the CEP152 parent route and
CEP350, and a seeded STIL that holds a wall cannot release its SAS-6,
which stays outside APC-FZR1 tagging (l05_cenatac) for longer.

Assumed: one wall set per seeded STIL, reversible contact, and no
conversion of the held state into finished centriole material, which
would need the unit mismatch between single SAS-6 chains here and
the matched sets of l01_cep135 resolved. That later step is unknown
here, not zero. Count the held state once toward STIL, PLK4, SAS-6
and the wall set.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cep135 import wall
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_stil import seeded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProcentrioleWallCapture(TransContact):
    source = (
        "PMID 22020124 direct STIL:CPAP binding and STIL-dependent "
        "CPAP targeting. Rates assumed: 1/(U T) encounter at unit "
        "partners and 2 T residence, the values l01_cep135 uses for "
        "its first cartwheel contact."
    )


held = cell.stock(cytosol, "stil_pstan_plk4_sass6_cenpj_wall", U)
# Seeded STIL and wall sets keep one policy each, in l05_stil and l12_cep350.
parts: tuple[Component, ...] = (
    ProcentrioleWallCapture(receptor=seeded, sites=wall,
                            occupied=held).named("l01b_stil_cpap_wall_capture"),
)
# Compare held wall sets and CEP135-route material at equal wall sets
# across STIL, and with PLK4 at zero so no STIL is seeded.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {held: 0 * U}

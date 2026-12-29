"""O00186. PMC3751566 supports PTP1B interaction and
dephosphorylation of Munc18c in adipocytes. Use Y521 as
the effective mark already resolved in l11_stx4_munc. Leave
the additional Y218/219 contribution unresolved. Assume the
dephosphorylated pool can again capture syntaxin 4.

Compare GLUT4 fusion during a second insulin pulse across
Munc18c accessibility, holding PTP1B input constant. Bound
PTP1B is unavailable for INSR reuse. Count one STXBP3 and
one ATP-derived phosphate per occupied enzyme until release.
The existing short-pulse STXBP3 inventory remains closed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_ghr_reset import GrowthReceptorReset, active, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_stx4_munc import free, modified
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuncReset(GrowthReceptorReset):
    source = (
        "Assume free pY521 Munc18c reaches ER PTP1B at the "
        "illustrative GHR encounter scale 1/(U T), with 0.5/T "
        "escape and 1/T hydrolysis. Water buffered. Assume "
        "prompt membrane reassociation competence after release."
    )


held = cell.stock(cytosol, "ptpn1_munc18c_py521", U)
route = MuncReset(enzyme=active, tail=modified, held=held, reset=free,
                  pi=phosphate_c, contact=1 / (U * T))
parts: tuple[Component, ...] = (route, Access(pool=held).named("ptpn1_munc18c_access"))
start: dict[Stock, Quantity] = {held: 0 * U}

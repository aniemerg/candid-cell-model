"""OPM-P26045-P10912. At fixed EPS15 input replace part of the
unmarked surface GHR pulse with ligand-activated pY534-only tails.
Compare EPS15 return to SPOPL and endocytic capture. A trapped tail
withholds one PTPN3, hydrolysis releases one Pi and returns the
receptor to the unmarked Y487/Y534 state. Keep SOCS2 pY487 input
separate. Ignore other marks on the two compared cohorts.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ptpn3 import active, phosphate_c
from runs.contributions.l05_ghr_reset import GrowthReceptorReset, reset
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import T


class Tyr534Reset(GrowthReceptorReset):
    source = (
        "PMID 12907755 Fig 5 PTP-H1 trapping selective for human "
        "GHR pY534 among seven tested tails. Mammalian receptor "
        "dephosphorylation supports catalysis, site assignment "
        "extrapolated from binding. Borrow EPS15 encounter 1/(U T), "
        "PTP1B escape 0.5/T and hydrolysis 1/T. Water buffered."
    )


tail = cell.stock(cytosol, "surface_ghr_py534", U)
held = cell.stock(cytosol, "ptpn3_ghr_py534", U)
parts: tuple[Component, ...] = (
    Tyr534Reset(enzyme=active, tail=tail, held=held, reset=reset, pi=phosphate_c,
                contact=1 / (U * T)),
    Access(pool=held).named("ptpn3_ghr_access"),
)
start: dict[Stock, Quantity] = {tail: 0 * U, held: 0 * U}

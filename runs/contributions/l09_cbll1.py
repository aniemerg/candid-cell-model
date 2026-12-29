"""Junctional phosphorylation diverts E-cadherin from actin capture.

R-HSA-9934753 specifies CBLL1:p-2Y-CDH1 and six ubiquitins. PMC3298002
supports direct phosphotyrosine recognition by dimeric Hakai. Model the
curated two-mark substrate without inferring a requirement for both
marks or a particular chain linkage. R-HSA-9934751 specifies ten ATP
and two CTNNA1 released per event. Represent the CTNNB1 branch as
two l01_cdh1_actin docked units, each with pre-existing Ser marks and
glycans implicit. Each receives two Tyr marks on CDH1 and effective
phosphate on both beta and p120. Carry the remaining two phosphate
equivalents as unresolved catenin modifications, without assigning
positions. Assume rapid separation of marked p120 before Hakai docking.
HepG2 observations summarized in Reactome link FYN and SRC activation
to CBLL1 recruitment. Use junctional FYN as a replaceable Src-family
activity proxy for the two marks, with no inferred site preference.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cdh1_actin import docked
from runs.contributions.l12_ctnna1 import single
from runs.contributions.l09_cdh1_tag import CadherinTagging
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nephrin import fyn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HakaiCapture(Component):
    source = (
        "Pool ten kinase transfers, borrowing the nephrin unit phosphorylation "
        "scale with one limiting ATP encounter. Reuse the MDM2 binding scale. "
        "One CBLL1 dimer stays on the substrate throughout ubiquitination."
    )
    mobile: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    phosphobeta: Stock = reads_amount(U)
    phosphop120: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * mobile * atp,
                 per_cycle=[move(2, mobile, primed), move(10, atp, adp),
                            form(2, alpha), form(2, phosphobeta), form(2, phosphop120)],
                 publish_extent=True)
    bind = cycle(rate=binding * primed * enzyme,
                 per_cycle=[move(1, primed, occupied), spend(1, enzyme)])
    detach = cycle(rate=escape * occupied,
                   per_cycle=[move(1, occupied, primed), form(1, enzyme)])


class HakaiTransfer(CadherinTagging):
    source = (
        "Borrow MDM2 effective rate and one precharged donor package per Ub. "
        "The tagged complex remains intact pending sorting or editing."
    )


active = cell.stock(cytosol, "active_cbll1_dimers", U)
phosphobeta = cell.stock(cytosol, "junction_released_py_ctnnb1", U)
phosphop120 = cell.stock(cytosol, "junction_released_py_ctnnd1", U)
primed = cell.stock(cytosol, "surface_2py_cdh1", U)
stages = tuple(cell.stock(cytosol, f"cbll1_2py_cdh1_ub_{i}", U) for i in range(7))
capture = HakaiCapture(mobile=docked, alpha=single, phosphobeta=phosphobeta, phosphop120=phosphop120,
                        kinase=fyn, atp=atp_c, adp=adp_c, primed=primed,
                       enzyme=active, occupied=stages[0])
steps = tuple(
    HakaiTransfer(complexed=stages[i], donor=donor, product=stages[i+1]).named(f"hakai_ub_{i+1}")
    for i in range(6)
)
parts: tuple[Component, ...] = (
    capture, *steps, Access(pool=active).named("cbll1_access"),
    Access(pool=stages[0]).named("cbll1_bound_access"),
    synthesis(active, 0.025 * U / T, source="Assume assembly balances 0.25 U free dimers."),
    degradation(active, 0.1 / T, source="Borrow FYN lifetime. Protect bound dimers."),
)
# Supply FYN and docked contacts. Compare free CTNNA1 and actin
# attachment. Each stage retains one CDH1 and E3 with its index in Ub.
start: dict[Stock, Quantity] = {
    active: 0.25 * U, primed: 0 * U, phosphobeta: 0 * U, phosphop120: 0 * U,
    **{s: 0 * U for s in stages},
}

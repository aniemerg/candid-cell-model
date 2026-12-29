"""A phosphotyrosine route competes with MDM2 for mobile E-cadherin.

R-HSA-9934753 specifies CBLL1:p-2Y-CDH1 and six ubiquitins. PMC3298002
supports direct phosphotyrosine recognition by dimeric Hakai. Model the
curated two-mark substrate without inferring a requirement for both
marks or a particular chain linkage. Assume CTNNB1 stays associated.
HepG2 observations summarized in Reactome link FYN and SRC activation
to CBLL1 recruitment. Use junctional FYN as a replaceable Src-family
activity proxy for the two marks, with no inferred site preference.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ank3 import pair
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
        "Pool two kinase transfers, borrowing the nephrin unit phosphorylation "
        "scale with one limiting ATP encounter. Reuse the MDM2 binding scale. "
        "One CBLL1 dimer stays on the substrate throughout ubiquitination."
    )
    mobile: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * mobile * atp,
                 per_cycle=[move(1, mobile, primed), move(2, atp, adp)])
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
primed = cell.stock(cytosol, "surface_2py_cdh1_ctnnb1", U)
stages = tuple(cell.stock(cytosol, f"cbll1_2py_cdh1_ctnnb1_ub_{i}", U) for i in range(7))
capture = HakaiCapture(mobile=pair, kinase=fyn, atp=atp_c, adp=adp_c, primed=primed,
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
# Supply FYN and mobile pairs. Count each stage toward E3, CDH1 and
# CTNNB1, with its index giving the explicit number of ubiquitins.
start: dict[Stock, Quantity] = {active: 0.25 * U, primed: 0 * U, **{s: 0 * U for s in stages}}

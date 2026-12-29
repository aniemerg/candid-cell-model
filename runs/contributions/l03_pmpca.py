"""Q10713, PMID 25808372, Reactome R-HSA-8949649.
PMPCA recognizes precursors and PMPCB carries the catalytic
site. Require a mature pair for matrix presequence cleavage,
including the two successive cuts of frataxin in l03_mpp_fxn.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_timm23_sort import mpp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MppPair(Component):
    source = (
        "Assume 1/(U T) association as for client capture. "
        "At 0.2 U PMPCA and 0.25 U PMPCB recover the previous "
        "0.05 U/T assembled supply. Include metal in mature beta."
    )
    recognition: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=joining * recognition * catalytic,
                     per_cycle=[spend(1, recognition), spend(1, catalytic), form(1, enzyme)],
                     publish_extent=True)


alpha = cell.stock(matrix, "free_mature_pmpca", U)
beta = cell.stock(matrix, "free_mature_pmpcb", U)
# Assume faster orphan loss than total hepatocyte PMPCA turnover
# (62.796 and 61.8 h, PMID 29449567 row 3484). No measured free
# lifetime. Choose twice the existing MPP loss slope for both.
parts: tuple[Component, ...] = (
    MppPair(recognition=alpha, catalytic=beta, enzyme=mpp),
    *(part for chain, amount, label in ((alpha, 0.07, "pmpca"), (beta, 0.075, "pmpcb"))
      for part in (
          Access(pool=chain).named(label + "_pairing_access"),
          synthesis(chain, amount * U / T, source="Balance orphan loss and pairing by effective matrix delivery."),
          degradation(chain, 0.1 / T, source="Assume 10 T mean orphan lifetime."),
      )),
)
# Compare mature FXN as alpha supply varies. Each dimer contains
# one of each chain even when bound to a precursor or leader.
start: dict[Stock, Quantity] = {alpha: 0.2 * U, beta: 0.25 * U}

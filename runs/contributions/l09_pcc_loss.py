"""R-HSA-3065959, unresolved matrix peptidase. Select intact PCC
as in l03_pccb. PMID 20725044 supports six biotin-bearing PCCA and
six PCCB per holoenzyme. Interpret the Reactome biocytin output per
biotin site. Compare propionyl-CoA consumption and methylmalonyl-CoA
supply at equal assembly with varying matrix peptidase availability.
No cytosolic biotin credit without transport. Keep the twelve chain
remainders separately from six released lysine-biotin equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pccb import pcc
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PccRetirement(Component):
    source = (
        "PMID 29449567 human non-dividing hepatocyte PCCA 221.694 "
        "and 215.116 h, PCCB 223.217 and 243.651 h. Borrow PCCA "
        "mean 218.405 h for intact-complex loss at 1 U unspecified "
        "activity, using local 10 min/T from l03_acacb. Gene totals "
        "do not measure complex lifetime. Lump disassembly, digestion "
        "and water supply, with no specific protease assigned."
    )
    enzyme: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    breakdown = parameter(0.693147 / (218.405 * 6 * U * T), nonnegative=True)
    retire = cycle(rate=breakdown * enzyme * complexed,
                   per_cycle=[spend(1, complexed), form(6, conjugate), form(6, alpha),
                              form(6, beta)], publish_extent=True)


activity, biocytin, alpha, beta = states = tuple(cell.stock(matrix, name, U) for name in (
    "unresolved_hcbx_peptidase", "biocytin", "pcca_minus_biocytin_fragments", "pccb_fragments",
))
parts: tuple[Component, ...] = (
    PccRetirement(enzyme=activity, complexed=pcc, conjugate=biocytin, alpha=alpha, beta=beta),
    synthesis(activity, 0 * U / T, source="Optional activity pulse. Endogenous amount unknown."),
    degradation(activity, 0.05 / T, source="Assume 20 T residence as for free PCCB."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

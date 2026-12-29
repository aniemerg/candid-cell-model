"""P31930 R-HSA-9866132, PMID 28844695. Use the matrix
side of mammalian inner membrane complex III. Allocate one
UQCRC1 with one UQCRC2 per protomer. Treat the paired core
as a stoichiometric requirement, without claiming an isolated
stable dimer. GO:0031625 binding does not specify ubiquitin
transfer or a degradation rate.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l03_uqcc6 import FinalSubunit
from runs.contributions.l03_uqcrh import complement
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CorePair(FinalSubunit):
    source = (
        "Borrow 0.5/(U T) UQCR11 joining slope for core pairing "
        "and allocation to the remaining finite CIII components. "
        "Assume rapid folding after TOM, TIM23-PAM and MPP "
        "processing and stable paired subunits over the pulse."
    )


precursor = cell.stock(cytosol, "precursor_uqcrc1", U)
first = cell.stock(matrix, "mature_uqcrc1", U)
second = cell.stock(matrix, "mature_uqcrc2", U)
paired = cell.stock(matrix, "uqcrc1_uqcrc2_pair", U)
other = cell.stock(matrix, "ciii_sets_without_cyc1_uqcrh_cores", U)
# Mathieson PMID 29449567 row 5251, nondividing human hepatocyte
# UQCRC1 half-lives 224.995 and 218.812 h. Whole-protein mean
# as free-chain proxy at 10 min/T may underestimate orphan loss.
loss = 0.693147 / (221.9035 * 6 * T)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("uqcrc1", precursor, first)
parts += (
    CorePair(precursor=first, subunit=second, product=paired).named("ciii_pair_cores"),
    CorePair(precursor=paired, subunit=other, product=complement).named("ciii_allocate_cores"),
    Access(pool=first).named("matrix_uqcrc1_access"),
    degradation(first, loss, source="Use total UQCRC1 half-life as a proxy."),
)
# With hinge and CYC1 supplied vary UQCRC2. Each allocated core
# shortens the free first-chain inventory by one and can support
# one new quinol-oxidizing unit after CYTB and UQCR11 addition.
start.update({s: 0 * U for s in (precursor, first, second, paired, other)})

"""MAR03522. Human fibroblast study PMID 9469587 assigns
C11 dimethylnonanoylcarnitine production to peroxisomal
processing and implicates CACT and CPT2 in subsequent C9
formation. Take the 4R fraction after export as a conditional
input. Neither stereoisomer proportion nor export rate is
known. No CPT1 charge for the preformed ester. Reuse the
oleoylcarnitine dilute exchange assumptions and enzyme turnover.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_branched_c11 import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt2, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


outer = cell.stock(cytosol, "4r_8_dimethylnonanoylcarnitine", U)
ester = cell.stock(matrix, "4r_8_dimethylnonanoylcarnitine", U)
parts: tuple[Component, ...] = (
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_branched_c11"),
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=coa,
                   right=donor, coproduct=inner).named("cpt2_branched_c11"),
    Access(pool=ester).named("branched_c11_ester_access"),
    Access(pool=donor).named("branched_c11_coa_access"),
)
# Compare C9 delivery at equal outer C11 with restricted CACT.
# Through thiolysis one C11 ester yields C9-CoA and acetyl-CoA
# using two matrix CoA and returning one free cytosolic carnitine.
start: dict[Stock, Quantity] = {outer: 0 * U, ester: 0 * U}

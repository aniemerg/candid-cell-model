"""P35555, PMID 12807887. Cell adhesion to fibrillin-1 microfibrils
via alpha5-beta1. As in l11_iqsec1 assign the whole beta1 cohort
to alpha5 in this comparison. Exclude alternative alpha-specific
matrix pulses. The POGLUT EGF-site reporter alone does not establish
an intact integrin-binding molecule. Supply exposed sites on mature
extracellular fibrillin independently.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_emilin1 import EmilinContact
from runs.contributions.l12_krit1 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrillinContact(EmilinContact):
    source = (
        "Reuse the matrix ligand port for one accessible fibrillin "
        "site per talin-engaged receptor, irrespective of microfibril "
        "size. Assume 1 T capture at unit input and 2 T residence. "
        "Require matrix release before talin exit and ARF5 uptake."
    )


sites = cell.stock(cytosol, "matrix_fibrillin1_alpha5_sites", U)
occupied = cell.stock(cytosol, "fibrillin1_alpha5_beta1_talin", U)
parts: tuple[Component, ...] = (
    FibrillinContact(receptor=attached, trimer=sites, bound=occupied),
)
# Compare free tail return and uptake at fixed talin and variable matrix
# availability. Count occupied once toward sites, beta1 and talin.
start: dict[Stock, Quantity] = {sites: 0 * U, occupied: 0 * U}

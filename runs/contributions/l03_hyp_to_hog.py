"""Human-GEM MAR20192, PMID 25697095 for upstream PRODH2.
Human HYDROXYPRODEG-PWY assigns hydroxyglutamate semialdehyde
oxidation to ALDH4A1 and erythro-4-hydroxyglutamate transfer to
GOT2 (EC 2.6.1.23). Pool cyclic and opened semialdehyde as for
P5C. Select the 2-oxoglutarate acceptor and early forward pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_prodh2 import product
from runs.contributions.l03_got2 import active as got2, glutamate, alpha_ketoglutarate
from runs.contributions.l03_hoga1 import hog
from runs.contributions.l05_aldh4a1 import P5COxidation, active, nad, nadh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class HydroxySemialdehyde(P5COxidation):
    source = (
        "Assume the same dilute rate as unhydroxylated aldehyde. "
        "Buffer water and protons. Retain the hydroxyl substituent."
    )


class HydroxyglutamateTransfer(Component):
    source = "Assume PLP-loaded GOT2 with the same dilute slope as aspartate under HOGA1 removal."
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transferred: Stock = reads_amount(U)
    k = parameter(0.143 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=k * enzyme * amino * keto,
                     per_cycle=[move(1, amino, product), move(1, keto, transferred)], publish_extent=True)


hydroxy = cell.stock(matrix, "erythro_4_hydroxyglutamate", U)
parts: tuple[Component, ...] = (
    HydroxySemialdehyde(enzyme=active, precursor=product, oxidized=nad, reduced=nadh, product=hydroxy),
    HydroxyglutamateTransfer(enzyme=got2, amino=hydroxy, keto=alpha_ketoglutarate,
                             product=hog, transferred=glutamate),
)
# With initial HOG set to zero vary PRODH2 input. One C5 yields
# C3 pyruvate and C2 glyoxylate while its nitrogen enters glutamate.
start: dict[Stock, Quantity] = {hydroxy: 0 * U}

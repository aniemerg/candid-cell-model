"""Human-GEM MAR20192, PMID 25697095 for upstream PRODH2.
Human HYDROXYPRODEG-PWY assigns hydroxyglutamate semialdehyde
oxidation to ALDH4A1 and erythro-4-hydroxyglutamate transfer to
GOT2 (EC 2.6.1.23). MAR08097 and PMC3372638 Fig 1 distinguish
cyclic hydroxy-P5C from the aldehyde used by P5CDH. Use the EC 2.6.1.23 2-oxoglutarate acceptor alongside
the MAR08098 oxaloacetate alternative. Assume an early forward
pulse with HOGA1 removal and negligible mixed-site occupancy.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_prodh2 import product
from runs.contributions.l03_got2 import active as got2, glutamate, alpha_ketoglutarate, oxaloacetate, aspartate
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_hoga1 import hog
from runs.contributions.l05_aldh4a1 import P5COxidation, active, nad, nadh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class RingOpening(Component):
    source = (
        "Spontaneous imine hydrolysis and condensation in buffered water. "
        "Assume equal 1/T rates for sensitivity to trapping by ALDH4A1. "
        "The pH-dependent matrix open fraction is unknown."
    )
    cyclic: Stock = reads_amount(U)
    open_chain: Stock = reads_amount(U)
    opening = parameter(1 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    hydrolyze = flow(source=cyclic, target=open_chain, rate=opening * cyclic, publish_total=True)
    condense = flow(source=open_chain, target=cyclic, rate=closing * open_chain, publish_total=True)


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


aldehyde = cell.stock(matrix, "hydroxyglutamate_semialdehyde", U)
hydroxy = cell.stock(matrix, "erythro_4_hydroxyglutamate", U)
parts: tuple[Component, ...] = (
    RingOpening(cyclic=product, open_chain=aldehyde).named("hyp_to_hog_ringopening"),
    Access(pool=aldehyde).named("hydroxy_semialdehyde_access"),
    HydroxySemialdehyde(enzyme=active, precursor=aldehyde, oxidized=nad, reduced=nadh, product=hydroxy),
    HydroxyglutamateTransfer(enzyme=got2, amino=hydroxy, keto=alpha_ketoglutarate,
                             product=hog, transferred=glutamate).named("hydroxyglutamate_akg"),
    # GOT2 can pass the PMP nitrogen to oxaloacetate as in
    # l03_got2. Borrow equal dilute rate without equating affinities.
    HydroxyglutamateTransfer(enzyme=got2, amino=hydroxy, keto=oxaloacetate,
                             product=hog, transferred=aspartate).named("hydroxyglutamate_oaa"),
    Access(pool=hydroxy).named("matrix_hydroxyglutamate_access"),
)
# With initial HOG set to zero vary PRODH2 input. One C5 yields
# C3 pyruvate and C2 glyoxylate while its nitrogen enters glutamate
# or aspartate. Increasing OAA can divert C4 from citrate synthesis.
start: dict[Stock, Quantity] = {aldehyde: 0 * U, hydroxy: 0 * U}

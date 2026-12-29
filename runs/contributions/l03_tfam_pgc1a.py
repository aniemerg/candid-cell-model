"""R-HSA-2466391 PMIDs 18343819 and 11340167. Select the
deacetylated AMPK 2P form from l10_pgc1a as the eligible
phosphorylated coactivator. No phosphate removal upon release.
Use the same TFAM promoter and transcript as PPRC1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gabp import dimer
from runs.contributions.l03_tfam_promoter import nrf1, promoter, message
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pgc1a import product
from runs.nuclear_inventory import cell, nucleus


class PartnerChoice(Component):
    source = (
        "Assume one NRF1 dimer, GABP heterodimer and phosphorylated "
        "PGC-1 alpha per occupied site. Match PPRC1 branch encounter, "
        "residence and transcript output with permissive processing."
    )
    nrf1: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    gabp: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=k * nrf1 * coactivator * gabp * promoter,
                 per_cycle=[spend(1, nrf1), spend(1, coactivator), spend(1, gabp), move(1, promoter, bound)],
                 publish_extent=True)
    reset = cycle(rate=turnover * bound,
                  per_cycle=[form(1, nrf1), form(1, coactivator), form(1, gabp), move(1, bound, promoter)],
                  publish_extent=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=turnover * bound, publish_total=True)


bound = cell.stock(nucleus, "tfam_nrf1_pgc1a_2p_gabp", U)
parts: tuple[Component, ...] = (
    PartnerChoice(nrf1=nrf1, coactivator=product, gabp=dimer, promoter=promoter, bound=bound, message=message),
    Access(pool=promoter).named("tfam_promoter_access"),
    Access(pool=product).named("pgc1a_2p_access"),
)
# Vary SIRT1 at fixed PPRC1. Count TFAM loci as free plus both
# occupied forms. Bound coactivator is unavailable to CPT1A.
start: dict[Stock, Quantity] = {bound: 0 * U}

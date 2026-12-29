"""Q5VV67, PMID 16908542, PMC1636882. Borrow coordinated
PRC, NRF-1 and phospho-CREB promoter occupancy in serum-responsive
mammalian cells for a human CYCS cohort. Restrict to the inducible
fraction. Do not assign direct DNA recognition to PPRC1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_cycs_promoter import locus, message, nrf1
from runs.contributions.l03_tfam_promoter import prc
from runs.contributions.l06_creb1 import marked
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CycsCoactivation(Component):
    source = (
        "Assume one PRC, NRF1 dimer and two marked CREB1 chains "
        "per active promoter. Use unit recruitment and one T "
        "residence matching the alternative PGC-1 beta route. "
        "Assume available polymerase and prompt export."
    )
    coactivator: Stock = reads_amount(U)
    respiratory: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    recruit = parameter(1 / (U * U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=recruit * promoter * coactivator * respiratory * signal * signal,
                 per_cycle=[move(1, promoter, bound), spend(1, coactivator),
                            spend(1, respiratory), spend(2, signal)])
    reset = cycle(rate=turnover * bound,
                  per_cycle=[move(1, bound, promoter), form(1, coactivator),
                             form(1, respiratory), form(2, signal)])
    express = flow(source=external("implicit_nucleotides"), target=transcript,
                   rate=turnover * bound, publish_total=True)


bound = cell.stock(nucleus, "cycs_nrf1_pprc1_pcreb", U)
parts: tuple[Component, ...] = (
    CycsCoactivation(coactivator=prc, respiratory=nrf1, signal=marked,
                     promoter=locus, bound=bound, transcript=message),
    Access(pool=locus).named("cycs_coactivator_access"),
)
# Compare apo-CYCS and TFAM output at matched PRC as pCREB
# varies. Count both alternative complexes in promoter balance.
start: dict[Stock, Quantity] = {bound: 0 * U}

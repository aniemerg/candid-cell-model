"""R-HSA-1592250, PMIDs 18343819 and 15684387. HCF-1 bridges
PPRC1 and NRF-2 beta. Resolve coactivation on an already occupied
TFB1M promoter, recruiting one processed HCF-1 unit, one PPRC1
and one NRF1 dimer. Select one bridge per tetramer as an assumption.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gabp import occupied, message
from runs.contributions.l03_tfam_promoter import nrf1, prc
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PromoterCoactivation(Component):
    source = (
        "Assume association and release on GABP unit time scale. "
        "Double the TFB1M supply rate during coactivation as a "
        "directional comparison. Use identical implicit resources."
    )
    hcf: Stock = reads_amount(U)
    prc: Stock = reads_amount(U)
    nrf1: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    output_rate = parameter(2 / T, nonnegative=True)
    bridge = cycle(rate=k * hcf * prc * nrf1 * site,
                   per_cycle=[move(1, site, bound), spend(1, hcf), spend(1, prc), spend(1, nrf1)],
                   publish_extent=True)
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, site), form(1, hcf), form(1, prc), form(1, nrf1)],
                    publish_extent=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=output_rate * bound, publish_total=True)


hcf = cell.stock(nucleus, "processed_hcfc1", U)
bound = cell.stock(nucleus, "tfb1m_gabp_hcfc1_pprc1_nrf1", U)
parts: tuple[Component, ...] = (
    PromoterCoactivation(hcf=hcf, prc=prc, nrf1=nrf1, site=occupied, bound=bound, message=message),
    Access(pool=occupied).named("tfb1m_gabp_access"),
    Access(pool=hcf).named("processed_hcfc1_access"),
    synthesis(hcf, 0 * U / T, source="Optional processed HCF-1 cohort."),
    degradation(hcf, 0.1 / T, source="Borrow free PPRC1 lifetime of 10 T."),
)
# Each bridge retains both original GABP pairs while diverting PRC
# and NRF1 from TFAM. Compare translated TFB1M at fixed total promoters.
start: dict[Stock, Quantity] = {hcf: 0 * U, bound: 0 * U}

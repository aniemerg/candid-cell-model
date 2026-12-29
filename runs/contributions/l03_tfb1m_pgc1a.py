"""R-HSA-1592236 PMIDs 15684387 and 10412986. Start from the
existing GABP-bound TFB1M locus. Alternative to the PRC:HCF-1
branch. Choose the same deacetylated 2P coactivator as TFAM.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gabp import occupied, message
from runs.contributions.l03_tfam_promoter import nrf1
from runs.contributions.l10_pgc1a import product
from runs.nuclear_inventory import cell, nucleus


class TfbCoactivation(Component):
    source = (
        "Recruit one NRF1 dimer and one PGC-1 alpha per promoter "
        "already holding two GABP pairs. Match PRC unit binding "
        "and residence scales and two exported transcripts per T."
    )
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    output_rate = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=k * site * factor * partner,
                 per_cycle=[move(1, site, bound), spend(1, factor), spend(1, partner)],
                 publish_extent=True)
    reset = cycle(rate=off * bound,
                  per_cycle=[move(1, bound, site), form(1, factor), form(1, partner)],
                  publish_extent=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=output_rate * bound, publish_total=True)


bound = cell.stock(nucleus, "tfb1m_gabp_nrf1_pgc1a_2p", U)
parts: tuple[Component, ...] = (
    TfbCoactivation(site=occupied, bound=bound, factor=nrf1, partner=product, message=message),
)
# At fixed NRF1 compare helix 45 processing as HCF-1 varies.
# One bound promoter withholds one intact 2P factor from TFAM.
start: dict[Stock, Quantity] = {bound: 0 * U}

"""R-HSA-2466392 PMIDs 15684387 and 10412986. Choose the same
NRF1 dimer and deacetylated PPARGC1A 2P state as TFB1M. Compare
equal recruitment to the GABP tetramer and expression at both loci.
Use the existing TFB2M accessible promoter and translation route.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_tfb1m_pgc1a import TfbCoactivation
from runs.contributions.l03_tfb2m_promoter import occupied, message
from runs.contributions.l03_tfam_promoter import nrf1
from runs.contributions.l10_pgc1a import product
from runs.nuclear_inventory import cell, nucleus


bound = cell.stock(nucleus, "tfb2m_gabp_nrf1_pgc1a_2p", U)
parts: tuple[Component, ...] = (
    TfbCoactivation(site=occupied, bound=bound, factor=nrf1, partner=product,
                    message=message).named("tfb2m_pgc1a"),
)
# At limiting PPARGC1A vary TFB2M accessibility and follow TFB1M
# translation. Each bound locus withholds one factor and one dimer.
start: dict[Stock, Quantity] = {bound: 0 * U}

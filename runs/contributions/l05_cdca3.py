"""Human-GEM MAR12178. Select UGT2B7 for ER 3-O-glucuronidation.
PMID 23756370 associates human circulating CDCA-3G with UGT2B7.
PMC3815633 supports hepatic ether glucuronide formation by UGT2B7.
Do not infer quantitative contribution from serum associations.

Vary free chenodeoxycholate and compare hyocholate conjugation
and UGT1A3 C24 ester production. Count one CDCA in each occupied
enzyme and product and one UDP per glucuronide. Only free UGT2B7
undergoes turnover and serves HCA. Retain ether product in ER over
the pulse and buffer protons. No draw from peroxisomal CDCA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdca24 import BileAcidGlucuronidation, cdca, lumen, udp
from runs.contributions.l05_hca6 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CdcaEther(BileAcidGlucuronidation):
    source = (
        "Match UGT1A3 apparent 18.6 U midpoint, 1/T release and 1/T "
        "saturated transfer for equal-kinetics comparison. These are "
        "proxies for the unknown UGT2B7 rates. Use rapid ER access."
    )


held = cell.stock(cytosol, "er_ugt2b7_cdca", U)
product = cell.stock(cytosol, "er_cdca_3_glucuronide", U)
parts: tuple[Component, ...] = (
    CdcaEther(held=held, product=product, ugt=active, cdca=cdca, lumen=lumen, udp=udp),
    Access(pool=active).named("free_ugt2b7_access"),
    Access(pool=held).named("ugt2b7_cdca_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, product: 0 * U}

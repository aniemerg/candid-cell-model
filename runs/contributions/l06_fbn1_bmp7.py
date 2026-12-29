"""At matched soluble mature FBN1 compare LTBP1 incorporation with
varying BMP7 complex. Count one mature BMP7 dimer with its prodomain
pair in each free, captured or latent matrix unit. Preserve the separate
integrin epitope on incorporation. No free BMP7 release is inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_ltbp1 import LatentDeposition, mature, sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpSevenStorage(LatentDeposition):
    source = (
        "R-HSA-2396399 PMID 18339631 fibrillin binding via BMP prodomains. "
        "PMID 27059954 supports latency of fibrillin-bound BMP7. Assume "
        "one accessible N-terminal binding region competing with LTBP1 "
        "and stable storage after deposition. Match LTBP1 1/(U T) "
        "association, 0.5/T escape and 0.5/T matrix incorporation."
    )


complexed, bound, stored = (cell.stock(cytosol, name, U) for name in (
    "external_bmp7_prodomain_complex", "fbn1_bmp7_prodomain", "matrix_latent_bmp7",
))
parts: tuple[Component, ...] = (
    Access(pool=bound).named("fbn1_bmp7_access"),
    BmpSevenStorage(chain=mature, latent=complexed, bound=bound, exposed=sites, stored=stored),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (complexed, bound, stored)}

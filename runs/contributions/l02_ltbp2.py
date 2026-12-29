"""Q14767. PMID 17293099 reports N-terminal FBN1 competition with
LTBP1 (Kd 9.4 nM in the binding assay). PMID 17581631 supports
LTBP2-assisted targeting of fibulin-5 and elastin to FBN1 in human
skin fibroblasts. Follow only this matrix route with permissive Ca.
No basement-membrane-specific activity or latent TGF cargo assumed.

Compare LTBP1 storage and LOXL1 access at fixed mature FBN1 and
FBLN5 while varying extracellular LTBP2. Count one LTBP2 in bound,
deposited, held and retained states. The latter two include fibulin.
Retained counts spent matrix positions after patch delivery. Keep
the separate integrin epitope accessible on FBN1 incorporation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_ltbp4 import ElasticDeposition, cargo, fibulin, site
from runs.contributions.l06_ltbp1 import LatentDeposition, mature, sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FbnLtbpTwo(LatentDeposition):
    source = (
        "Use LTBP1 1/(U T) capture and 2 T escape and incorporation "
        "times. No calibration of effective sites in U against nM."
    )


class FibrillinTargeting(ElasticDeposition):
    source = "Assume one FBLN5 per deposited LTBP2 using LTBP4 residence and elastin transfer scales."


free, bound, deposited, held, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_ltbp2", "fbn1_ltbp2", "matrix_fbn1_ltbp2", "matrix_fbn1_ltbp2_fbln5",
    "matrix_spent_ltbp2_positions",
))
parts: tuple[Component, ...] = (
    Access(pool=bound).named("fbn1_ltbp2_access"),
    FbnLtbpTwo(chain=mature, latent=free, bound=bound, exposed=sites, stored=deposited),
    FibrillinTargeting(scaffold=deposited, fibulin=fibulin, held=held, cargo=cargo,
                       deposited=site, retained=retained),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

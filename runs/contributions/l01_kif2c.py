"""Aurora control of mobile MCAK availability to KIF18B.

Q99661, PMID 21820309 reports reduced KIF18B interaction after
MCAK phosphorylation by Aurora kinases. Use the unmodified chromosome
passenger cohort of Aurora B as an active representative after
envelope breakdown and assume mobile MCAK samples this location.
PMID 30578316 reports graded responses. Approximate a high-inhibition
state by excluding marked motor from new KIF18B encounters, without
inferring complete loss of its intrinsic motor function.

Vary chromosomal kinase at fixed motor supply. Compare astral complex
formation and soluble tubulin return. Include marked in the MCAK
balance with one representative ATP-derived phosphate until later
reset. The primary hepatocyte estimate of ~2010 total copies/cell
(PMID 35579278) cannot calibrate the accessible mitotic fraction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l01_kif18b import partner
from runs.contributions.l09_klhl13 import chromosomal
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AuroraMotorMark(FascinMark):
    source = (
        "Use shared single-transfer bookkeeping, low-load 1/(U² T) "
        "with one accessible mark per motor equivalent. Assume no "
        "dephosphorylation during initial recruitment."
    )


marked = cell.stock(cytosol, "mitotic_kif2c_aurora_mark", U)
parts: tuple[Component, ...] = (
    AuroraMotorMark(kinase=chromosomal, free=partner, marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}

parts = (*parts, *shared_draws(marked))

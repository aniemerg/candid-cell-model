"""Q9H0R6 PMID 19805282. Follow newly imported matrix QRSL1
joining GATB and GATC. l03_gatb owns the net tRNA reaction.
Treat QRSL1 hydrolysis RHEA:15889 as internal, with ammonia
channeled to GATB. Avoid a second glutamine debit or free NH4.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_gatb import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GatAssembly(Component):
    source = (
        "Select 1:1:1 assembly and a 1 T mean wait at unit partners. "
        "Q9H0R6 suggests QRSL1 supports GATB stability by similarity. "
        "Assume free GATB retires twice as fast as assembled units, "
        "other incoming subunits stable during this pulse."
    )
    glutaminase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * glutaminase * kinase * scaffold,
        per_cycle=[spend(1, glutaminase), spend(1, kinase), spend(1, scaffold), form(1, holo)],
        publish_extent=True,
    )


qrsl1 = cell.stock(matrix, "free_qrsl1", U)
gatb = cell.stock(matrix, "free_gatb", U)
gatc = cell.stock(matrix, "free_gatc", U)
route = GatAssembly(glutaminase=qrsl1, kinase=gatb, scaffold=gatc, holo=active)
# PMID 35579278 EV2 Tab3 row 8912 primary human hepatocytes:
# estimated median 38000 QRSL1 copies/cell. Ploidy and assembled
# fraction unresolved. No conversion to U or added basal supply.
parts: tuple[Component, ...] = (
    route, Access(pool=gatb).named("free_gatb_access"),
    degradation(gatb, 0.1 / T, source="Illustrative unprotected GATB loss."),
)
# Compare extra QRSL1 at equal imported B and C above the unchanged
# baseline. Each extra active unit retains one of each subunit and
# enables repeated use of EARS2-produced Glu-tRNA Gln.
start: dict[Stock, Quantity] = {qrsl1: 0 * U, gatb: 0 * U, gatc: 0 * U}

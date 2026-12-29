"""Q5T5U3. PMID 16184169 supports alpha-catenin recruitment
to epithelial adherens junctions. Compare actin attachment and
Golgi localization of ARHGAP21 at equal CTNNA1 and varying ARF1.
One mobile contact holds one CTNNA1 and one ARHGAP21. Handoff
returns the latter and retains the p120-positive junction unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cdh1_actin import single, sites, docked
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arhgap21 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CateninRecruitment(SkaPairing):
    source = (
        "Assume one CTNNA1 monomer per available scaffold and "
        "spatial exclusion from the Golgi cohort. Borrow ARF1 "
        "association 1/(U T) and release 0.5/T."
    )


class CateninHandoff(Component):
    source = (
        "Model a scaffolding contribution independent of catalytic "
        "GAP activity. Assume twofold local enrichment relative to "
        "a 1/(U T) encounter. Preserve direct basal docking."
    )
    complex_pool: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    transfer = parameter(2 / (U * T), nonnegative=True)
    deliver = cycle(rate=transfer * complex_pool * vacant,
                    per_cycle=[move(1, vacant, occupied), spend(1, complex_pool), form(1, recycled)],
                    publish_extent=True)


pair = cell.stock(cytosol, "arhgap21_ctnna1", U)
parts: tuple[Component, ...] = (
    CateninRecruitment(first=free, second=single, pair=pair),
    Access(pool=pair).named("arhgap21_ctnna1_access"),
    CateninHandoff(complex_pool=pair, vacant=sites, occupied=docked, recycled=free),
)
start: dict[Stock, Quantity] = {pair: 0 * U}

"""Q5T481, PMID 35427468. RS phosphorylation favors nuclear
localization, C-terminal phosphorylation favors cytoplasmic RNP
granules without excluding nuclear access. Human cardiomyocyte
TNPO3 dependence from doi:10.1038/s41467-023-39965-6. Compare
equal import-competent RS-marked cohorts with and without additional
C-terminal marks. Pre-existing marks avoid assigning uncertain
kinases or site stoichiometry. Resolve only the incremental granule
retention. Pool nuclear forms after import for RYR2 splice choice.
Count RBM20 once per free, retained, importing, nuclear or RYR2
state. Assume rapid TNPO3 recycling and buffered Ran exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_rbm20 import factor
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CardiacImport(Component):
    source = "Assume equal TNPO3 capture at 1/(U T) and 1 T passage for accessible forms."
    ordinary: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * ordinary * carrier,
                 per_cycle=[move(1, ordinary, loaded), spend(1, carrier)])
    bind_marked = cycle(rate=encounter * marked * carrier,
                        per_cycle=[move(1, marked, loaded), spend(1, carrier)])
    deliver = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, nuclear), form(1, carrier)], publish_extent=True)


ordinary, marked, carrier, loaded, sites, retained = (
    cell.stock(cytosol, key, U) for key in (
        "rbm20_phospho_rs", "rbm20_phospho_rs_ct", "free_tnpo3", "tnpo3_rbm20",
        "rbm20_granule_sites", "granule_rbm20",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=marked).named("rbm20_granule_access"),
    Access(pool=carrier).named("tnpo3_access"),
    # Borrow 2/(U T) capture and 2 T residence from MAP1B granule retention.
    CapPartner(cap=marked, partner=sites, occupied=retained).named("rbm20_granule_retention"),
    CardiacImport(ordinary=ordinary, marked=marked, carrier=carrier, loaded=loaded, nuclear=factor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ordinary, marked, carrier, loaded, sites, retained)}

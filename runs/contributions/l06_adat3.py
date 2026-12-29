"""Q96EY9 and R-HSA-6782311. Human HEK293T tagged protein imaging
(PMID 25916855) suggests ADAT2-dependent nuclear localization of ADAT3.
Assume a 1:1 cytosolic pair enters together. No activity assigned to
ADAT3 alone. Nuclear activity and loss remain with l05_hetadat.

Resolve a finite cohort in place of part of the initial nuclear stock.
No extra synthesis of either chain. For an exclusively pulse-driven
comparison set l05_hetadat.supply rate to zero. Count the cytosolic
pair and nuclear complex in both totals. Follow Ala and Ser precursor
competition and delivery to ADAT1 and SARS1 at fixed ADAT2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_hetadat import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdatTransport(Component):
    source = (
        "Assume 1 T encounter at the existing 1 U complex scale, "
        "1 T transit matching precursor maturation, and 2 T mean "
        "residence before escape. Transport machinery implicit."
    )
    catalytic: Stock = reads_amount(U)
    regulatory: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    combine = cycle(rate=binding * catalytic * regulatory,
                    per_cycle=[spend(1, catalytic), spend(1, regulatory), form(1, pair)])
    separate = cycle(rate=off * pair,
                     per_cycle=[spend(1, pair), form(1, catalytic), form(1, regulatory)])
    enter = flow(source=pair, target=nuclear, rate=transit * pair, publish_total=True)


adat2 = cell.stock(cytosol, "free_adat2", U)
adat3 = cell.stock(cytosol, "free_adat3", U)
pair = cell.stock(cytosol, "import_competent_adat2_adat3", U)
parts: tuple[Component, ...] = (
    AdatTransport(catalytic=adat2, regulatory=adat3, pair=pair, nuclear=active),
    Access(pool=pair).named("hetadat_import_access"),
)
start: dict[Stock, Quantity] = {adat2: 0 * U, adat3: 0 * U, pair: 0 * U}

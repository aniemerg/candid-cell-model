"""P55010. Human multifactor complex study PMC3258154 supports
eIF2-eIF5 association but did not detect inhibition of spontaneous GDP
release. Represent competition for the factor, leaving intrinsic GDP
chemistry implicit. Borrow eIF2B displacement direction from yeast
work summarized in PMID 25486352 as a replaceable human assumption.
Do not transfer yeast GDP stabilization (doi:10.1038/nature09003).

At fixed total eIF5 compare CDH1 start recognition and 40S recovery
with capture on and off. Count held once in eIF5, eIF2 and bound GDP.
Return GDP-loaded factor to existing exchange routes before reloading.
Existing turnover applies to free eIF5 only. Hepatocyte copies and
hours do not calibrate active U or T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_cdh1_translation import eif5
from runs.contributions.l05_exchange import spent
from runs.contributions.l10_cyclase import eif2b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PostInitiation(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    gdp_form: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    exchange: Stock = reads_amount(U)
    # Assume capture competes with l05_exchange recharge at 1 U
    # eIF5. Split the 1/T reference release equally between basal
    # return and displacement at 1 U supplemental eIF2B.
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    displace = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(rate=bind * free * gdp_form,
                    per_cycle=[move(1, gdp_form, held), spend(1, free)])
    return_factors = cycle(rate=(off + displace * exchange) * held,
                           per_cycle=[move(1, held, gdp_form), form(1, free)], publish_extent=True)


held = cell.stock(cytosol, "eif2_gdp_eif5", U)
parts: tuple[Component, ...] = (
    PostInitiation(free=eif5, gdp_form=spent, held=held, exchange=eif2b),
)
start: dict[Stock, Quantity] = {held: 0 * U}
